"""Dossier 1108 - independent verifier V.
Linear response of the cold, supported host charge; drag on a point mass;
comparison with Chandrasekhar; merger times; bars.
Units: kpc, km/s, Msun, Gyr (1 kpc/(km/s) = 0.9778 Gyr)."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import erf
from scipy.integrate import quad, solve_ivp

G = 4.30091e-6                      # kpc (km/s)^2 / Msun
a0 = 1.132e-10*3.0857e19/1e6        # (km/s)^2/kpc
KPC_KMS_GYR = 0.9778
kappa = 0.1                         # kpc^2

def Vp(q):   # V'(q)
    return 2*q*((1-q/a0)**-0.5 - 1)
def Vpp(q):
    t = q/a0
    return 2*((1-t)**-0.5 - 1) + t*(1-t)**-1.5

def q_of_gb(gb):        # equilibrium of a cold charge, kappa negligible
    return brentq(lambda q: Vp(q)-gb, 1e-12*a0, a0*(1-1e-15))

# ---------- MW baryons (spherical approximation) ----------
def Mb_point(r): return 6e10
def Mb_real(r):         # Hernquist bulge + exponential disc (enclosed, spherical approx)
    Mbul, ab = 1.0e10, 0.6
    Md, Rd = 5.0e10, 2.6
    x = r/Rd
    return Mbul*r**2/(r+ab)**2 + Md*(1-np.exp(-x)*(1+x))

def charge_profile(Mb, r):
    """GKR law charge field q, density rho_c, nu_par, nu_perp."""
    gb = G*Mb(r)/r**2
    q = q_of_gb(gb)
    h = 1e-4*r
    f = lambda rr: rr**2*q_of_gb(G*Mb(rr)/rr**2)
    rho = (f(r+h)-f(r-h))/(2*h)/(4*np.pi*G*r**2)
    return dict(gb=gb, q=q, rho=rho, npar=Vpp(q), nperp=Vp(q)/q,
                Vc=np.sqrt((gb+q)*r))

# ---------- dispersion relation ----------
def omega2(rho, npar, nperp, mu, k):
    """omega^2(k) = 4 pi G rho [nu_par mu^2 + nu_perp (1-mu^2) + kappa k^2]"""
    return 4*np.pi*G*rho*(npar*mu**2 + nperp*(1-mu**2) + kappa*k**2)

# ---------- proper linear-response drag (uniform medium) ----------
def L_linear(rho, npar, nperp, V, kmin_geom, kmax, angle, nk=160, nphi=120, nc=4001):
    """Generalised Coulomb log L (F = 4 pi G^2 M^2 rho / V^2 * L), any angle between V and p.
    L = (V^2/2pi) Int k^2 dk dphi Sum_roots |c| k/(k^2 |df/dc|),  f = k^2c^2V^2 - omega^2(k,mu)."""
    ks = np.geomspace(kmin_geom, kmax, nk)
    ph = (np.arange(nphi)+0.5)*2*np.pi/nphi
    cs = np.linspace(-1, 1, nc)
    C, PH = np.meshgrid(cs, ph, indexing='ij')
    S = np.sqrt(np.clip(1-C*C, 0, None))
    MU = S*np.cos(PH)*np.sin(angle) + C*np.cos(angle)
    vals = []
    for k in ks:
        F = k*k*C*C*V*V - omega2(rho, npar, nperp, MU, k)
        sc = np.sign(F[:-1])*np.sign(F[1:]) < 0
        i, j = np.nonzero(sc)
        f0, f1 = F[i, j], F[i+1, j]
        t = f0/(f0-f1)
        c0 = cs[i] + t*(cs[1]-cs[0])
        fp = (f1-f0)/(cs[1]-cs[0])
        acc = np.sum(np.abs(c0)*k/np.abs(fp))
        vals.append(acc*2*np.pi/nphi)
    vals = np.array(vals)
    return V**2/(2*np.pi)*np.trapezoid(vals, ks)

def L_linear_perp_analytic(rho, npar, nperp, V, kmin_geom, kmax):
    """Closed form for V perpendicular to p, kappa included in k_min only (checks numeric)."""
    Oc2 = 4*np.pi*G*rho
    dn = npar-nperp
    kmin_res = np.sqrt(Oc2*nperp/max(V*V-Oc2*kappa, 1e-30))
    lo = max(kmin_res, kmin_geom)
    a = Oc2*dn/V**2
    return quad(lambda k: 1/(k*np.sqrt(1+a/k**2)), lo, kmax, limit=200)[0], kmin_res

def chi(X): return erf(X)-2*X*np.exp(-X*X)/np.sqrt(np.pi)

# ---------- NFW LCDM ----------
H0 = 70.0/1000   # km/s/kpc
rhocrit = 3*H0**2/(8*np.pi*G)
M200 = 1.0e12; cnfw = 10.0
r200 = (3*M200/(4*np.pi*200*rhocrit))**(1/3)
rs = r200/cnfw
mfac = np.log(1+cnfw)-cnfw/(1+cnfw)
def Mnfw(r): x = r/rs; return M200*(np.log(1+x)-x/(1+x))/mfac
def rho_nfw(r): x = r/rs; return M200/(4*np.pi*rs**3*mfac)/(x*(1+x)**2)
def sigma_nfw(r):  # isotropic Jeans, total potential NFW + baryons
    integ = quad(lambda s: rho_nfw(s)*G*(Mnfw(s)+Mb_real(s))/s**2, r, 50*r200, limit=200)[0]
    return np.sqrt(integ/rho_nfw(r))

if __name__ == "__main__":
    print(f"a0 = {a0:.1f} (km/s)^2/kpc ; r200(NFW 1e12, c=10) = {r200:.0f} kpc, V200 = {np.sqrt(G*M200/r200):.0f}")
    print("\n=== Q1: medium coefficients, omega0 vs Omega ===")
    print(" model   r   g_b/a0  q/a0   nu_par  nu_perp  rho_c[Msun/pc3]  Vc   w_perp/Om  w_par/Om  c_kappa")
    for name, Mb in (("point", Mb_point), ("real", Mb_real)):
        for r in (2, 4, 6, 8, 20, 50, 100, 200):
            P = charge_profile(Mb, r)
            Om = P['Vc']/r
            Oc = np.sqrt(4*np.pi*G*P['rho'])
            print(f" {name:5s} {r:4d} {P['gb']/a0:7.4f} {P['q']/a0:6.3f} {P['npar']:7.3f} {P['nperp']:7.3f}"
                  f"  {P['rho']/1e9:9.2e}  {P['Vc']:5.0f}  {Oc*np.sqrt(P['nperp'])/Om:7.3f}  {Oc*np.sqrt(P['npar'])/Om:7.3f}  {Oc*np.sqrt(kappa):5.2f}")
