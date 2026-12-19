"""Dossier 1222 - verifier V. Lengths, wall surface energy, required 'type II' numbers, controls.

Units: kpc, km/s, Msun (energy density Msun (km/s)^2/kpc^3). Constants as in 1216 (recomputed here).
Local selection energy at fixed charge (1216, relative to lam = 0):
    E(lam) = Pi(lam) - g lam + lam (U1 + q^2/2)/4piG - lam^2 q^2/8piG ,  g = sigma*^2 rho ,  Pi = Pi0 lam/(1+lam).
Each piece is linear or concave in lam, so at coexistence (E(1) = E(0) = 0) E >= 0 on [0,1]: a real-field wall has
tension gamma = int_0^1 sqrt(2 K_u E(lam(u))) du > 0 (type I behaviour, no second length).
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

out = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

G = 4.30091e-6; FOURPIG = 4 * np.pi * G
KPC = 3.0857e19; MSUN = 1.98847e30
A0 = 1.132e-10 * KPC / 1e6
SIGS = 248.0
J_PER_M3 = MSUN * 1e6 / KPC**3; J_PER_M = MSUN * 1e6 / KPC
PI0 = 3.45105e-15 / J_PER_M3
KU = 4e29 / J_PER_M
ELL = np.sqrt(KU / PI0)
C_KMS = 299792.458
HBAR = 1.054571817e-34; HPL = 2 * np.pi * HBAR; EV = 1.602176634e-19; CMS = 2.99792458e8

def s_of(x): return np.sqrt(np.clip(1 - x / A0, 1e-300, None))
def V(x): s = s_of(x); return A0**2 * (1 - s)**3 * (5 / 3 + s)
def dV(x): s = s_of(x); return 2 * x * (1 / s - 1)
def d2V(x): s = s_of(x); return 1 / s + 1 / s**3 - 2
def U1(x): return 0.5 * x**2 + V(x)
def Pi(l): return PI0 * l / (1 + l)

def E_sel(l, q, g):
    return Pi(l) - g * l + l * (U1(q) + q**2 / 2) / FOURPIG - l**2 * q**2 / (2 * FOURPIG)

p(f"constants: Pi0 = {PI0:.4e} Msun(km/s)^2/kpc^3 ; K_u = {KU:.4e} Msun(km/s)^2/kpc ; ell = sqrt(K_u/Pi0) = {ELL:.1f} kpc")

# ---------------- Milky Way edge ----------------
Mb, ab, N, rex = 6e10, 3.0, 1.214e12, 180.0
gb = lambda r: G * Mb / (r + ab)**2
def q_law(gv): return brentq(lambda x: dV(x) - gv, 1e-12, A0 * (1 - 1e-14), xtol=1e-14)
def M_law(r): return r**2 * q_law(gb(r)) / G
def rho_law(r, h=1e-3): return (M_law(r + h) - M_law(r - h)) / (2 * h) / (4 * np.pi * r**2)
qN = G * N / rex**2
rho_ex = rho_law(rex)
RHOBAR = PI0 / (25.1 * SIGS**2)
p(f"MW: q_N(r_ex)/a0 = {qN / A0:.4f} ; q^2/8piG = {qN**2 / (2 * FOURPIG) / PI0:.3f} Pi0 ; rho_law(r_ex) = {rho_ex:.3e} = {rho_ex / RHOBAR:.0f} rhobar_c ;"
  f" sigma*^2 rho = {SIGS**2 * rho_ex / PI0:.1f} Pi0")

# ---------------- coexistence wall tension (real order parameter) ----------------
def wall(q, g=None):
    if g is None:   # coexistence: E(1) = 0
        g = U1(q) / FOURPIG + PI0 / 2
    us = np.linspace(0, 1, 4001); lam = np.sin(np.pi * us / 2)**2
    W = E_sel(lam, q, g)
    gamma = np.trapezoid(np.sqrt(2 * KU * np.clip(W, 0, None)), us)
    # 10-90 % (in lam) width from du/dx = sqrt(2W/K_u)
    lo, hi = np.searchsorted(lam, 0.1), np.searchsorted(lam, 0.9)
    integrand = 1 / np.sqrt(2 * np.clip(W[lo:hi], 1e-300, None) / KU)
    width = np.trapezoid(integrand, us[lo:hi])
    return gamma, width, W.min(), g, W.max()

p("\nCoexistence walls (planar, rigid charge):  q/a0 | g (Pi0) | min E | barrier max (Pi0) | gamma (Pi0*ell) | 10-90% width (kpc)")
for qa in [0.0, 0.005, 0.01, 0.02, 0.046, 0.1, 0.2, 0.4]:
    q = qa * A0
    gam, wid, Wmin, g, Wmax = wall(q)
    p(f"   {qa:6.3f} | {g / PI0:8.3f} | {Wmin / PI0:+.1e} | {Wmax / PI0:8.4f} | {gam / (PI0 * ELL):8.4f} | {wid:8.1f}")
# scaling exponent of gamma with q in the field-dominated regime
qs = np.array([0.1, 0.2, 0.4]) * A0
gs = np.array([wall(q)[0] for q in qs])
p("   d ln gamma / d ln q (q/a0 = 0.1 -> 0.4):", np.round(np.diff(np.log(gs)) / np.diff(np.log(qs)), 3),
  " -> n ~ 1 (fixed K_u, barrier ~ q^2), not the n = 2 of 1219")
# random check of positivity over (q, Pi0 scaling)
rng = np.random.default_rng(2); worst = np.inf
for _ in range(2000):
    q = rng.uniform(0, 0.9) * A0; g = U1(q) / FOURPIG + PI0 / 2
    lam = np.linspace(0, 1, 401); worst = min(worst, np.min(E_sel(lam, q, g)[1:-1]))
p(f"   2000 random coexistence states: min_(0<lam<1) E = {worst / PI0:+.2e} Pi0 (>= 0: tension positive)")

# ---------------- lengths ----------------
p("\nLengths at the MW law edge (r_ex = 180 kpc):")
gam0, xi0, *_ = wall(qN)
p(f"   xi_u (10-90 % coexistence width at q_N) = {xi0:.0f} kpc ; ell = {ELL:.0f} kpc ; birth length ell_A = 157 kpc (|A|/Pi0)^-1/2")
w0 = np.sqrt(FOURPIG * rho_ex * d2V(qN))            # (km/s)/kpc
p(f"   rotor oscillation omega0 = sqrt(4piG rho V'') = {w0:.3e} km/s/kpc  (V''(q_N) = {d2V(qN):.4f}) ; 2pi/omega0 = {2*np.pi/w0 * KPC/1e3/3.156e16:.1f} Gyr")
kap = 2e-9
lamD = np.sqrt(kap / d2V(qN))
p(f"   longitudinal length in the domain, cohesion: sqrt(kappa/V'') = {lamD:.2e} kpc (kappa <= 2e-9 kpc^2)")
for mev in [6, 12]:
    m = mev * 1e-3 * EV / CMS**2
    w0_si = w0 * 1e3 / KPC
    lq = np.sqrt(HBAR / (2 * m * w0_si)) / KPC
    ldb = HBAR / (m * 200e3) / KPC
    p(f"   m c^2 = {mev} meV: quantum length sqrt(hbar/2m omega0) = {lq:.2e} kpc ; hbar/(m*200 km/s) = {ldb:.2e} kpc ({ldb*KPC:.1e} m)")
lamGM = C_KMS / np.sqrt(FOURPIG * rho_ex)
p(f"   transverse ('gravitomagnetic London') length c/sqrt(4piG rho) = {lamGM:.3e} kpc")
p(f"   kappa_GL: longitudinal <= {lamD / xi0:.1e} (type I) ; transverse vs xi_u : {lamGM / xi0:.0f} ; transverse vs xi_Psi: ~1e27-1e28")
eGM = (173.0 / C_KMS)**2 * qN**2 / (2 * FOURPIG)
p(f"   energy scale of the transverse sector ~ (V/c)^2 q^2/8piG = {eGM / PI0:.1e} Pi0  (deficit >= 1.6 Pi0)")

# ---------------- what a type-II negative surface energy would have to be ----------------
p("\nHypothetical GL type-II surface energy sigma(R) = -1.104 lam_L e_c(R), e_c = U1(q)/4piG + Pi0/2 (coexistence):")
p("   outward pressure = -(1/4piR^2) d(4piR^2 sigma)/dR = (1.104 lam_L/R) [Pi0 - 2 q^2/8piG] (linear U1): outward only if q^2/8piG < Pi0/2")
cases = [("wide r0=250 w=600", 1.63, 550.0), ("wide r0=180 w=600", 1.83, 480.0),
         ("mid r0=180 w=100", 17.31, 230.0), ("thin r0=180 w=25", 76.37, 192.0)]
for name, F, R in cases:
    qR = G * N / R**2
    B = qR**2 / (2 * FOURPIG)
    lev = PI0 - 2 * B
    msg = f"lam_L >= {F * PI0 * R / (1.104 * lev):6.0f} kpc (= {F * PI0 * R / (1.104 * lev) / ELL:.1f} ell)" if lev > 0 else "impossible: pulls INWARD for any lam_L"
    p(f"   {name:20s}: F = {F:6.2f} Pi0, R_h = {R:4.0f} kpc, q^2/8piG = {B / PI0:5.3f} Pi0 -> {msg}")
# 1219 equivalence: wall energy of Ghat lam' = 2|k| ell q^2/8piG ; GL type I: 1.886 xi e_c
for k in [4.2, 8.5]:
    p(f"   1219 term |k| = {k}: wall energy = {2*k:.1f} ell * q^2/8piG -> GL type-I xi_eq = {2*k*ELL/1.886/1e3:.2f} Mpc")

# ---------------- reading B: vortices in a rotating charge condensate ----------------
p("\nReading B, rotating charge condensate (neutral-superfluid limit, lam_L >> R):")
Om = 0.035 * 173.0 / 100.0                       # spin-parameter estimate, km/s/kpc
Om_si = Om * 1e3 / KPC
for mev in [6, 12]:
    m = mev * 1e-3 * EV / CMS**2
    kq = HPL / m
    a = np.sqrt(kq / (2 * Om_si))
    p(f"   m c^2 = {mev} meV: circulation quantum h/m = {kq:.1f} m^2/s = {kq / (KPC * 1e3):.2e} kpc km/s ;"
      f" vortex spacing at Omega = {Om:.3f} km/s/kpc: {a:.2e} m = {a / 1.496e11:.3f} AU")
p(f"   electric (Gauss) flux of q per boson = 4piG m (m = 10 meV: {4*np.pi*6.674e-11*10e-3*EV/CMS**2:.1e} m^3/s^2) : no quantum at galactic scale")

# ---------------- H_c(T) analogues ----------------
p("\nCritical-field law:")
for t in [0.0, 0.25, 0.5, 0.75, 1.0]:
    gg = 1.0
    qc2 = 1 - t                      # q_c^2 / (8 pi G g) with t = Pi0 / 2g (linear U1)
    p(f"   t = Pi0/2g = {t:4.2f}: q_c^2/q_c^2(0) = {qc2:.3f} ; GL near Tc (1-t)^2 = {(1-t)**2:.3f} ;"
      f" two-fluid (1-t^2)^2 = {(1-t**2)**2:.3f} ; ideal BEC (reading C, gain per condensed particle) 1-t^1.5 = {1-t**1.5:.3f}")
p("   isothermal halo: cost/gain = (q^2/8piG)/(sigma*^2 rho) = sigma^2/sigma*^2 (field-like, not temperature-like);"
  " Hardy: polarisable iff V > V_inf (larger sigma helps)")

open(__file__.replace(".py", "_out.txt"), "w").write("\n".join(out) + "\n")
