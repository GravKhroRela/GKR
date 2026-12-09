# Q1 (and Q4 layer variant): tidal retention of a polarised LMC whose charge
# does not feel its own gravity (retained by baryons only).
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
G = 4.30091e-6          # kpc (km/s)^2 / Msun
a0 = 1.132e-10*3.0857e19/1e6   # (km/s)^2/kpc  (= 3493)
kms_kpc_Myr = 1.0227e-3 # 1 km/s = 1.0227e-3 kpc/Myr

# ---------------- LMC baryons (literature) ----------------
# stars: 2.7e9 Msun (van der Marel+2002), exp. disc R_d = 1.5 kpc
# gas  : HI+He ~ 0.6e9 Msun (Kim+1998 HI 4.4e8 x1.36), R_d ~ 2.5 kpc
def Mexp(r, M, Rd):     # spherical-equivalent enclosed mass of exp. disc
    x = r/Rd; return M*(1 - (1+x)*np.exp(-x))
def Mb_LMC(r): return Mexp(r, 2.7e9, 1.5) + Mexp(r, 0.6e9, 2.5)
def gb_LMC(r): return G*Mb_LMC(r)/r**2
# article's law: q = a0 t(2-t), g_b = 2 a0 t^2 (2-t)/(1-t)
def q_of_gb(gb):
    gb = np.atleast_1d(gb); out = np.empty_like(gb)
    for i, g in enumerate(gb):
        t = brentq(lambda t: 2*a0*t*t*(2-t)/(1-t) - g, 1e-12, 1-1e-12)
        out[i] = a0*t*(2-t)
    return out
def q_LMC(r): return q_of_gb(gb_LMC(r))
def Mc_LMC(r): return q_LMC(r)*r**2/G          # charge enclosed (spherical)
def Mtot_LMC(r): return Mb_LMC(r) + Mc_LMC(r)
for r in [2, 5, 8.7, 15, 30]:
    print(f"LMC law: r={r:5.1f} kpc  Vb={np.sqrt(gb_LMC(r)*r):5.1f}  V={np.sqrt((gb_LMC(r)+q_LMC(r)[0])*r):5.1f} km/s  Mtot={Mtot_LMC(r)[0]:.2e}")
print("obs: V_c(8.7 kpc) = 91.7 +- 18.8 km/s (van der Marel & Kallivayalil 2014)")

# ---------------- MW potential (literature-like) ----------------
# NFW halo M200 = 1.0e12, c = 10 + Hernquist bulge/disc 6e10, a = 3 kpc
H0 = 0.07; rho_c = 3*H0**2/(8*np.pi*G)   # Msun/kpc^3 with H in km/s/kpc
def nfw_params(M200, c):
    R200 = (3*M200/(4*np.pi*200*rho_c))**(1/3)
    rs = R200/c; Mn = M200/(np.log(1+c) - c/(1+c)); return rs, Mn
def mw_model(M200):
    rs, Mn = nfw_params(M200, 10.)
    Mbar, ab = 6e10, 3.0
    def Menc(r): x = r/rs; return Mn*(np.log(1+x) - x/(1+x)) + Mbar*r**2/(r+ab)**2
    def dens(r): x = r/rs; return Mn/(4*np.pi*rs**3)/(x*(1+x)**2) + Mbar*ab/(2*np.pi*r*(r+ab)**3)
    return Menc, dens
for M200 in [0.8e12, 1.0e12, 1.3e12]:
    Menc, dens = mw_model(M200)
    print(f"MW M200={M200:.1e}: Vc(50)={np.sqrt(G*Menc(50)/50):.0f}  Vc(100)={np.sqrt(G*Menc(100)/100):.0f} km/s  M(<50)={Menc(50):.2e}")

def tidal_den(D, L, Menc, dens):
    # King/Jacobi denominator (Omega^2 - d2Phi/dr2), instantaneous
    Om2 = (L/D**2)**2
    d2Phi = -2*G*Menc(D)/D**3 + 4*np.pi*G*dens(D)
    return Om2 - d2Phi
def rt_solve(den, restoring):
    f = lambda r: restoring(r) - den*r
    rr = np.logspace(-1, 2.5, 400); v = np.array([f(r) for r in rr])
    idx = np.where(v < 0)[0]
    if len(idx) == 0: return rr[-1]
    i = idx[0]; return brentq(f, rr[i-1], rr[i]) if i > 0 else rr[0]
rest_pol = lambda r: gb_LMC(r)                     # polarised: baryons only
rest_nonpol = lambda r: gb_LMC(r) + q_LMC(r)[0]    # self-gravity of law charge

# present-day: circular-orbit (flat Vc) and pericentre (v=321 tangential-ish)
print("\n--- present-day tidal radius, D=50 kpc ---")
for Vc in [180, 200, 230]:
    den_circ = 2*Vc**2/50**2
    for lab, vt in [("circ", Vc), ("peri v_t=310", 310)]:
        den = (vt/50)**2 + Vc**2/50**2 if lab != "circ" else den_circ
        rp = rt_solve(den, rest_pol); rn = rt_solve(den, rest_nonpol)
        print(f"Vc={Vc} {lab:13s}: r_t(pol)={rp:5.2f} kpc  M_att={Mtot_LMC(rp)[0]:.2e} | r_t(law charge self-grav.)={rn:5.1f} kpc M={Mtot_LMC(rn)[0]:.2e}")

# ---------------- orbit history (first infall) ----------------
# Galactocentric present LMC (Kallivayalil+2013): x=(-1,-41,-28) kpc, v=(-57,-226,221) km/s
x0 = np.array([-1., -41., -28.]); v0 = np.array([-57., -226., 221.])
print(f"\n|x0|={np.linalg.norm(x0):.1f} kpc |v0|={np.linalg.norm(v0):.0f} km/s")
def orbit(M200, T=3000.):
    Menc, dens = mw_model(M200)
    def rhs(t, y):
        r = np.linalg.norm(y[:3]); a = -G*Menc(r)/r**3*y[:3]
        return np.concatenate([y[3:]*kms_kpc_Myr, a*kms_kpc_Myr])  # v in km/s; a in (km/s)/Myr
    sol = solve_ivp(rhs, [0, -T], np.concatenate([x0, v0]), max_step=2., rtol=1e-8, atol=1e-8, dense_output=True)
    return sol, Menc, dens
Mref = 1.4e11
res = {}
for M200 in [0.8e12, 1.0e12, 1.3e12]:
    sol, Menc, dens = orbit(M200)
    t = sol.t; X = sol.y[:3].T; V = sol.y[3:].T
    D = np.linalg.norm(X, axis=1); L = np.linalg.norm(np.cross(X, V), axis=1)
    i_peri = np.argmin(D[t > -1500]);
    rt = np.array([rt_solve(tidal_den(D[k], L[k], Menc, dens), rest_pol) for k in range(len(t))])
    Mt = Mtot_LMC(rt)
    # cumulative stripping going forward in time: running min from the past
    order = np.argsort(t); Mt_f = Mt[order]; t_f = t[order]; D_f = D[order]; X_f = X[order]
    Mcum = np.minimum.accumulate(Mt_f)
    acc_unit = 1/D_f**2       # pull on MW centre per unit LMC mass (direction ignored -> upper bound weight)
    for W in [1000., 2000.]:
        sel = t_f >= -W
        w = acc_unit[sel]; dt = np.gradient(t_f[sel])
        Meff_inst = np.sum(Mcum[sel]*w*dt)/np.sum(w*dt)
        # delayed stripping: stripped charge still pulls for 300 Myr
        tdel = t_f[sel] - 300.
        Mdel = np.interp(tdel, t_f, Mcum)
        Meff_del = np.sum(Mdel*w*dt)/np.sum(w*dt)
        res[(M200, W)] = (Meff_inst, Meff_del)
        print(f"MW M200={M200:.1e} window {W:.0f} Myr: D_peri={D[i_peri]:.1f} kpc at t={t[t>-1500][i_peri]:.0f} Myr; "
              f"D(-1Gyr)={np.interp(-1000, t_f, D_f):.0f}, D(-2Gyr)={np.interp(-2000, t_f, D_f):.0f}; r_t now={rt[0]:.2f}; "
              f"M_eff inst={Meff_inst:.2e}, delayed={Meff_del:.2e} -> reflex {21*Meff_inst/Mref:.1f}-{25*Meff_del/Mref:.1f} km/s")
np.save('/home/claude/gkr/dossier_1105/V/q1_res.npy', np.array([[k[0], k[1], *v] for k, v in res.items()]))
