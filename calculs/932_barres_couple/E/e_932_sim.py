"""932 E — barre rigide de Dehnen (2000) dans un halo de particules tests (simulation restreinte).
Mesure le moment cinétique transféré au halo, ventilé selon le rayon initial des particules.
Unités : kpc, Gyr, M_sun."""
import numpy as np, sys, os
from scipy.optimize import brentq
from scipy.interpolate import interp1d
from scipy.integrate import cumulative_trapezoid
rng = np.random.default_rng(int(os.environ.get('GRAINE', '932')))
G = 4.4985e-6
Mb, ab = 6e10, 3.0
M200, c = 1.2e12, 10.0
H = 0.0692; rhoc = 3*H**2/(8*np.pi*G)
r200 = (3*M200/(4*np.pi*200*rhoc))**(1/3); rs = r200/c
mu = lambda x: np.log(1+x)-x/(1+x)
Mnfw = lambda r: M200*mu(r/rs)/mu(c)
Mbar = lambda r: Mb*r**2/(r+ab)**2
fb = Mb/M200
# --- halo contracté (Blumenthal), sur une grille
rg = np.logspace(-2, np.log10(r200), 600)
def ri_of_rf(rf):
    return brentq(lambda ri: ri*Mnfw(ri)-rf*(Mbar(rf)+(1-fb)*Mnfw(ri)), rf*1e-3, rf*50)
Md = np.array([(1-fb)*Mnfw(ri_of_rf(r)) for r in rg])
Mdark = interp1d(np.log(rg), Md, fill_value='extrapolate')
Mhalo_tot = Md[-1]
rho_d = np.gradient(Md, rg)/(4*np.pi*rg**2)
# --- potentiel total sphérique
Mtot = Md + Mbar(rg)
gr = G*Mtot/rg**2
Phi = cumulative_trapezoid(gr[::-1], rg[::-1], initial=0)[::-1] - G*Mtot[-1]/rg[-1]
Phi_of_r = interp1d(rg, Phi, fill_value='extrapolate')
acc_of_r = interp1d(rg, gr, fill_value='extrapolate')
# --- Eddington : f(E) = (1/sqrt(8) pi^2) d/dE  int_{psi_min}^{E} (drho/dpsi) dpsi / sqrt(E - psi), psi = -Phi > 0
psi = -Phi                      # décroît avec r
drho_dpsi = np.gradient(rho_d, psi)
dfun = interp1d(psi[::-1], drho_dpsi[::-1], bounds_error=False, fill_value=0.0)
psimin = psi[-1]
uq, wq = np.polynomial.legendre.leggauss(200)
def I_of_E(E):
    umax = np.sqrt(max(E-psimin, 0.0)); u = 0.5*umax*(uq+1); w = 0.5*umax*wq
    return np.sum(w*2*dfun(E-u*u))
Eg = np.linspace(psimin, psi[0], 2000)[1:]
Ig = np.array([I_of_E(E) for E in Eg])
fg = np.clip(np.gradient(Ig, Eg)/(np.sqrt(8)*np.pi**2), 0, None)
f_of_E = interp1d(Eg, fg, bounds_error=False, fill_value=(fg[0], 0.0))
# --- tirage : r selon M(r), puis v par rejet sur f(E) v^2
N = int(sys.argv[1]) if len(sys.argv) > 1 else 300000
u = rng.uniform(0, 1, N//2)
r = interp1d(Md/Md[-1], rg)(np.clip(u, Md[0]/Md[-1], 1))
ps = -Phi_of_r(r); vesc = np.sqrt(2*np.clip(ps-psimin, 1e-12, None))
v = np.empty_like(r)
todo = np.arange(len(r))
fmax = np.array([np.max(f_of_E(ps_i - 0.5*(np.linspace(0, 1, 60)*ve)**2)*(np.linspace(0, 1, 60)*ve)**2) for ps_i, ve in zip(ps, vesc)])*1.2
while len(todo):
    vt = rng.uniform(0, 1, len(todo))*vesc[todo]
    acc = rng.uniform(0, 1, len(todo))*fmax[todo] < f_of_E(ps[todo]-0.5*vt**2)*vt**2
    v[todo[acc]] = vt[acc]; todo = todo[~acc]
def iso(n):
    cth = rng.uniform(-1, 1, n); ph = rng.uniform(0, 2*np.pi, n); sth = np.sqrt(1-cth**2)
    return np.stack([sth*np.cos(ph), sth*np.sin(ph), cth], 1)
X = iso(len(r))*r[:, None]; V = iso(len(r))*v[:, None]
# départ calme pour m = 2 : chaque particule a une jumelle tournée de 90°
Rot = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
X = np.vstack([X, X@Rot.T]); V = np.vstack([V, V@Rot.T])
r0 = np.linalg.norm(X, axis=1)
m = Mhalo_tot/len(X)
# --- barre de Dehnen, amplitude cohérente avec une barre de 1e10 M_sun (a = 3,5 ; b = 1,2 kpc)
Rb = 3.5; Mbarre = 1e10; aB, bB = 3.5, 1.2
Abar = 0.75*G*Mbarre*(aB**2-bB**2)/5/Rb**3   # tel que Phi = -Abar (Rb/r)^3 (R/r)^2 cos 2(phi-Om t) pour r > Rb
vc = lambda rr: np.sqrt(rr*acc_of_r(rr))
Rcr = 1.2*Rb; Om = vc(Rcr)/Rcr
t_grow = 1.0
def amp(t):
    if t >= t_grow: return 1.0
    xi = 2*t/t_grow-1
    return 3/16*xi**5-5/8*xi**3+15/16*xi+0.5
def bar_force(X, t):
    x, y, z = X[:, 0], X[:, 1], X[:, 2]
    R2 = x*x+y*y; r2 = R2+z*z; rr = np.sqrt(r2)
    s = rr/Rb
    U = np.where(s >= 1, -s**-3, s**3-2)
    dU = np.where(s >= 1, 3*s**-4, 3*s**2)/Rb
    ph = Om*t
    cx, sy = np.cos(ph), np.sin(ph)
    xr = x*cx+y*sy; yr = -x*sy+y*cx          # repère de la barre
    C2 = (xr*xr-yr*yr)/r2                    # (R/r)^2 cos 2(phi - Om t)
    A = Abar*amp(t)
    PhiB = A*U*C2
    # gradient
    dC2_dxr = 2*xr/r2 - 2*(xr*xr-yr*yr)*xr/r2**2
    dC2_dyr = -2*yr/r2 - 2*(xr*xr-yr*yr)*yr/r2**2
    dC2_dz = -2*(xr*xr-yr*yr)*z/r2**2
    gxr = A*(dU*xr/rr*C2 + U*dC2_dxr); gyr = A*(dU*yr/rr*C2 + U*dC2_dyr); gz = A*(dU*z/rr*C2 + U*dC2_dz)
    gx = gxr*cx - gyr*sy; gy = gxr*sy + gyr*cx
    return -np.stack([gx, gy, gz], 1)
def force(X, t):
    rr = np.linalg.norm(X, axis=1)
    return -X*(acc_of_r(rr)/rr)[:, None] + bar_force(X, t)
dt = 0.001; T = 3.0; nsteps = int(T/dt)
bins = np.array([0, 0.5, 1, 1.5, 2, 3, 4, 6, 10, 20, 50, 1e4])*Rb
ib = np.digitize(r0, bins)-1
Lz0 = X[:, 0]*V[:, 1]-X[:, 1]*V[:, 0]
out = []
A_ = force(X, 0)
for k in range(nsteps):
    t = k*dt
    V += 0.5*dt*A_; X += dt*V; A_ = force(X, t+dt); V += 0.5*dt*A_
    if (k+1) % 50 == 0:
        dL = (X[:, 0]*V[:, 1]-X[:, 1]*V[:, 0]-Lz0)*m
        out.append([t+dt]+[dL[ib == j].sum() for j in range(len(bins)-1)])
        if (k+1) % 500 == 0: print('t=%.2f  dL_tot=%.4g' % (t+dt, dL.sum()), flush=True)
out = np.array(out)
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.environ.get('SORTIE', 'e932_sim.npz')), out=out, bins=bins, Om=Om, Rcr=Rcr, Abar=Abar, m=m, N=len(X), Mhalo=Mhalo_tot)
print('Om_p = %.2f /Gyr (%.1f km/s/kpc), R_CR = %.2f kpc, N = %d, Abar = %.4g' % (Om, Om/1.0227, Rcr, len(X), Abar))
