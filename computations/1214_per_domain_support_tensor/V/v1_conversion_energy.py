"""V-1214 / Q2 (option B): energy of converting charge between the 'supported' (s) and 'unsupported' (n)
components, at fixed position, inside a polarised host domain.

Analytic result being checked (see V_1214.md, Q2):
  gravity reads rho_s + rho_n, the latent heat reads rho_s + rho_n (B1, 'released once by the medium')
  => converting dm from n to s at x changes only E_II = int U(|X|):
       dE/dm (n -> s) = dE_II/drho_s(x) = -(Lambda_rhobar(x) - <Lambda_rhobar>)  =: |Lambda(x)|  (> 0 in a domain)
  B2 (latent heat reads rho_s only):  dE/dm (n -> s) = |Lambda(x)| - lambda sigma*^2.
  The number depends only on x: identical for host quanta and satellite quanta at the same point.
Spherical host: Lambda' = calU1'(q_s), Lambda = 0 at and beyond the wall R_w (S = 0 outside, mode zero fixed by
the slice mean, domains being a negligible volume fraction).

Part 1: finite-difference check of dE/dm = -Lambda on a toy spherical domain (units 4 pi G = 1, a0 = 1).
Part 2: Milky Way numbers (SI -> km/s), satellites, B1 margins and B2 sign; isolated galaxies under B2.
Part 3: option C orders of magnitude (phase mismatch relative to the clock).
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import cumulative_trapezoid as ctz

# ---------- constitutive functions (a0 = 1 unless rescaled) ----------
def U1(p):
    s = np.sqrt(1.0 - p)
    return p**2*(4*(2+s)/(3*(1+s)**2) - 0.5)
def dU1(p):
    s = np.sqrt(1.0 - p)
    return p + 2*p*(1/s - 1)
def dV(p):
    return 2*p*(1/np.sqrt(1.0 - p) - 1)
def q_of_gb(g):          # equilibrium of the supported charge: calV'(q) = g_b  (a0 = 1)
    if g <= 0: return 0.0
    f = lambda t: 2*t**2*(2-t)/(1-t) - g
    t = brentq(f, 0.0, 1-1e-15, xtol=1e-15)
    return t*(2-t)

print("=== Part 1: toy spherical domain, 4piG = 1, a0 = 1 ===")
G = 1/(4*np.pi)
Mb, ab = 30.0, 1.0
gb = lambda r: G*Mb/(r+ab)**2
r_ex, R_w = 25.0, 60.0
r = np.linspace(1e-3, R_w, 200001)
q_law = np.array([q_of_gb(gb(x)) for x in r])
# charge at the law for r < r_ex, exhausted (no excess charge) beyond: q ~ 1/r^2
q = np.where(r < r_ex, q_law, np.interp(r_ex, r, q_law)*(r_ex/r)**2)
Ms_enc = q*r**2/G
# energy E_II(q) = int_D calU1(q) 4 pi r^2 dr   (4piG = 1 so U = calU1)
def E_II(qarr):
    return np.trapezoid(U1(qarr)*4*np.pi*r**2, r)
Lam = ctz(dU1(q)[::-1], r[::-1], initial=0.0)[::-1]   # = -int_r^Rw calU1'(q) dr  (Lambda, <= 0)
E0 = E_II(q)
for r0 in (2.0, 10.0, 30.0):
    dm = 1e-6*Ms_enc[-1]
    # convert a thin shell at r0 from s to n: s enclosed mass drops by dm for r > r0, total mass unchanged
    q1 = q - np.where(r > r0, G*dm/r**2, 0.0)
    dE = E_II(q1) - E0            # gravity unchanged (total density unchanged), latent heat unchanged (B1)
    print(f"  r0={r0:5.1f}: dE/dm (s->n) = {dE/dm:+.6e} ; Lambda(r0) = {np.interp(r0, r, Lam):+.6e}"
          f" ; ratio = {dE/dm/np.interp(r0, r, Lam):.6f}")
print("  => s->n releases |Lambda|; n->s costs |Lambda| (B1), for any quantum at r0.")

print("\n=== Part 2: Milky Way host (SI), satellites ===")
Gsi = 6.674e-11; Msun = 1.989e30; kpc = 3.0857e19; a0 = 1.132e-10
sig_star = 248.0  # km/s
def gb_MW(rk):     # bulge Hernquist 1e10 (a = 0.7 kpc) + exponential disc 5e10 (Rd = 2.6 kpc), spherical mass
    Mbul = 1e10*rk**2/(rk+0.7)**2
    x = rk/2.6
    Mdisc = 5e10*(1 - (1+x)*np.exp(-x))
    return Gsi*(Mbul+Mdisc)*Msun/(rk*kpc)**2
def Lambda_profile(gbfun, r_ex, R_w, rmin=0.05, n=40000):
    rk = np.linspace(rmin, R_w, n)
    qq = np.array([q_of_gb(gbfun(x)/a0) for x in rk])*a0
    qex = np.interp(r_ex, rk, qq)
    qq = np.where(rk < r_ex, qq, qex*(r_ex/rk)**2)
    integrand = dU1(qq/a0)*a0                      # calU1'(q) in m/s^2
    I = ctz(integrand[::-1], rk[::-1]*kpc, initial=0.0)[::-1]   # int_R_w^r (negative dr) -> sign
    Lam = I*1e-6     # (m/s)^2 -> (km/s)^2 ; I = int_{Rw}^{r} ... = -int_r^{Rw}  => Lam <= 0
    return rk, Lam, qq
sats = [("LMC", 50, None), ("Draco", 76, 9.1), ("UMi", 76, 9.5), ("Sculptor", 86, 9.2), ("Sextans", 86, 7.9),
        ("Carina", 105, 6.6), ("Fornax", 147, 11.7), ("LeoII", 233, 6.6), ("LeoI", 254, 9.2)]
for (r_ex, R_w) in ((180, 450), (180, 600), (360, 600)):
    rk, Lam, qq = Lambda_profile(gb_MW, r_ex, R_w)
    Vf = (Gsi*6e10*Msun*a0)**0.25/1e3
    print(f"-- r_ex = {r_ex} kpc, wall R_w = {R_w} kpc (V_f(law) = {Vf:.0f} km/s) --")
    for rr in (1.0, 8.0, 20.0, 50.0):
        print(f"   r = {rr:5.1f} kpc : |Lambda| = {-np.interp(rr, rk, Lam):9.0f} (km/s)^2 = ({np.sqrt(-np.interp(rr, rk, Lam)):.0f} km/s)^2")
    rstar = brentq(lambda x: -np.interp(x, rk, Lam) - sig_star**2, 0.1, R_w-1)
    print(f"   B2: |Lambda| = sigma*^2 at r* = {rstar:.0f} kpc  (inside: host charge would convert s->n;"
          f" outside: any charge, satellites included, converts n->s)")
    for name, rs, sig in sats:
        L = -np.interp(rs, rk, Lam)
        s = f"   {name:9s} r={rs:3d}: B1 cost n->s = |Lambda| = {L:7.0f} (km/s)^2 = ({np.sqrt(L):3.0f} km/s)^2"
        if sig is not None:
            s += f" ; /(3 sigma^2) = {L/(3*sig**2):6.0f}"
        s += f" ; B2: dE/dm(n->s) = {L - sig_star**2:+7.0f} -> {'stays n' if L > sig_star**2 else 'CONVERTS to s'}"
        print(s)

print("\n=== Part 2b: isolated galaxies under B2 (law region must keep |Lambda| < sigma*^2) ===")
for Mb_, rex in ((1e8, 60), (1e9, 85), (3e9, 107), (1e10, 120), (3e10, 137), (1e11, 254)):
    a_h = 1.0*(Mb_/1e10)**0.3
    gfun = lambda rk, M=Mb_, a=a_h: Gsi*M*Msun/((rk+a)*kpc)**2
    Vf = (Gsi*Mb_*Msun*a0)**0.25/1e3
    out = []
    for fac in (2.5, 3.3):
        rk, Lam, qq = Lambda_profile(gfun, rex, fac*rex, rmin=0.02)
        L0 = -np.interp(0.5*a_h, rk, Lam)
        out.append(L0)
    print(f"  M_b = {Mb_:.0e}  V_f = {Vf:5.1f} km/s : |Lambda(r = a/2)| = {out[0]:8.0f} - {out[1]:8.0f} (km/s)^2"
          f"  -> |Lambda|/sigma*^2 = {out[0]/sig_star**2:.2f} - {out[1]/sig_star**2:.2f}")

print("\n=== Part 3: option C, phase mismatch relative to the clock (dimensionless, ~ (v^2/2 + dPhi)/c^2) ===")
c = 299792.458
for lab, v in (("satellite orbit rel. host", 200), ("MW vs CMB frame", 370), ("Local Group vs CMB", 620),
               ("Coma member (UDG)", 1000)):
    print(f"  {lab:28s}: v^2/2c^2 = {v**2/2/c**2:.2e}")
rk, Lam, qq = Lambda_profile(gb_MW, 180, 600)
# potential difference 8 kpc -> 150 kpc of the MW in the law zone:  int g dr  (g = calU1'(q) at equilibrium)
dphi = (-np.interp(8, rk, Lam)) - (-np.interp(150, rk, Lam))
print(f"  MW potential difference 8 -> 150 kpc: dPhi/c^2 = {dphi/c**2:.2e}  (> satellite term: the mismatch is set"
      f" by the potential and the absolute motion, not by the motion relative to the host)")
