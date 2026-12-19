"""1223 / V - Q1 part 1.
(a) Uniform states lam = 0 and lam = 1: lam = sin^2(pi u/2) is quadratic in du at both poles, so S2 (any coupling
    linear in lam) enters only at order du^4. E2(k) = (K_u k^2 + m^2)/2 per |du_k|^2: monotone. m^2 printed beyond r_ex
    (charge-free, q = G N / r^2) for the MW.
(b) S2 through the charge (only where charge and 0 < lam < 1 overlap): integrate out delta rho (cohesion pressure
    2 pi G kappa lam^3 rho^2, own field via Gauss) -> effective lam-kernel
        S(k) = -(sig*^4 k^2 + mu^2 X^2) / (4 pi G (V_mu + kappa lam^3 k^2)),
    V_mu = lam V'' mu^2 + lam (V'/q)(1-mu^2) - (1-lam)^2, X = V' + 2(1-lam) q.
    Lifshitz number N_L = sig*^4 / (4 pi G V_mu K_lam), K_lam = K_u / (pi^2 lam (1-lam)).
    = lam(1-lam) sig*^2 / (2 V_inf^2 V_mu) with V_inf^2 = 2 G K_u / (pi sig*^2).
    Linear response saturates at d lam ~ c_s^2 / sig*^2.
(c) Pointwise bound beyond r_ex: U_lam(|X|) >= 0 for every X (any vacuum polarisation), so
    e(lam) - e(0) >= Pi(lam) + K_u |grad u|^2 / 2 > 0.
"""
import numpy as np
from lib1223 import *

out = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

N = n_mw()
p(f"v0 constants: Pi0 = {PI0:.4e} Msun(km/s)^2/kpc^3, K_u = {KU:.4e}, ell = {ELL:.1f} kpc, N = {N:.4e} Msun, "
  f"sig*^4/(4piG K_u) = {SIGS**4/FOURPIG/KU:.3f}, sig*^2/(2 pi^2 V_inf^2) = {SIGS**2/(2*np.pi**2*VINF**2):.3f}")

# ---------- (a) uniform states beyond r_ex ----------
p("\n(a) Uniform states beyond r_ex (rho = 0, q = GN/r^2). m^2 = (pi^2/2) U_lam(0) about lam = 0 ; (pi^2/2) U_lam(1) about lam = 1")
p("    (U_lam(1) > 0 means lam = 1 is unstable at k = 0: the fastest mode is the uniform one, not a finite k).")
p("    r[kpc]  q/a0     q^2/8piG   U_lam(0)   U_lam(1)   [Pi0]   minimum of E2(k) at k =")
for r in [180, 250, 315, 400, 500, 600]:
    q = G * N / r**2
    Ul0 = (dPi(0) + (V(q) + q**2) / FOURPIG) / PI0
    Ul1 = (dPi(1) + V(q) / FOURPIG) / PI0
    p(f"    {r:5d}  {q/A0:.4f}  {q**2/(2*FOURPIG)/PI0:8.3f}  {Ul0:9.3f}  {Ul1:9.3f}          0 (both poles, K_u > 0)")

# ---------- (b) charge channel ----------
r = np.linspace(170, 190, 4001); qL, ML, rhoL = law_profile(r); i = 2000
q0, rho0 = qL[i], rhoL[i]
p(f"\n(b) S2 through the charge, MW at r = {r[i]:.0f} kpc (law): rho = {rho0/RHOBAR:.0f} rhobar, sig*^2 rho = {SIGS**2*rho0/PI0:.1f} Pi0, "
  f"q/a0 = {q0/A0:.4f}, V'' = {d2V(q0):.4f}, V'/q = {dV(q0)/q0:.4f}")
p("    lam   mu   V_mu      k_c or k_J [1/kpc]   N_L (Lifshitz)   k_min [1/kpc]  period [kpc]   d lam_sat = c_s^2/sig*^2")
for lam in [0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.99]:
    for mu in [1.0, 0.0]:
        Vmu = lam * d2V(q0) * mu**2 + lam * dV(q0) / q0 * (1 - mu**2) - (1 - lam)**2
        kap = KAPPA * lam**3
        Klam = KU / (np.pi**2 * lam * (1 - lam))
        X = dV(q0) + 2 * (1 - lam) * q0
        cs2 = FOURPIG * kap * rho0
        if Vmu > 0:
            kc = np.sqrt(Vmu / kap)
            NL = (SIGS**4 * Vmu - mu**2 * X**2 * kap) / (FOURPIG * Vmu**2 * Klam)
            # E2(k) = Klam k^2 - (sig^4 k^2 + mu^2 X^2)/(4piG (Vmu + kap k^2)) ; minimise numerically
            ks = np.geomspace(1e-3, 1e3, 200001)
            E = Klam * ks**2 - (SIGS**4 * ks**2 + mu**2 * X**2) / (FOURPIG * (Vmu + kap * ks**2))
            E0 = -(mu**2 * X**2) / (FOURPIG * Vmu)
            j = np.argmin(E)
            kmin = ks[j] if E[j] < E0 - 1e-12 * abs(E0) else 0.0
            per = 2 * np.pi / kmin if kmin > 0 else np.inf
            p(f"    {lam:.2f}  {mu:.0f}  {Vmu:+.4f}   k_c = {kc:7.3f}        {NL:10.1f}        {kmin:8.3f}      {per:8.2f}       {cs2/SIGS**2:.1e}")
        else:
            kJ = np.sqrt(-Vmu / kap)
            p(f"    {lam:.2f}  {mu:.0f}  {Vmu:+.4f}   k_J = {kJ:7.3f}   charge alone Jeans-unstable for k < k_J (lambda_J = {2*np.pi/kJ:.1f} kpc): no static uniform state")
p("    -> where V_mu > 0 (lam close to 1), N_L >> 1: the lam-rho co-modulation passes a Lifshitz point (N_L = 11-470);")
p("       linear response saturates at d lam ~ 1e-6 (c_s << sig*): it is the charge pile-up of the K_u layer, nonlinear.")

# ---------- (c) pointwise bound ----------
lam = np.linspace(1e-4, 1, 400)[:, None]; pp = np.linspace(0, 1, 400)[None, :]
U = U_lam_of_X(lam, pp * lam * A0 * 0.999)
p(f"\n(c) min over lam in (0,1], |X| in [0, lam a0) of U_lam(|X|) = {U.min():.3e} (>= 0) ; small-field check "
  f"U_lam(lam q)/(lam(2-lam) q^2/2) at q = 0.01 a0, lam = 0.5: {U_lam_of_X(0.5, 0.5*0.01*A0)/(0.5*1.5*(0.01*A0)**2/2):.4f}")
p("    => beyond r_ex, for ANY lam pattern and ANY divergence-free vacuum polarisation: e - e(lam=0) >= Pi(lam) + K_u|grad u|^2/2 > 0.")

open(__file__.replace(".py", "_out.txt"), "w").write("\n".join(out) + "\n")
