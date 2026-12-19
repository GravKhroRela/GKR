"""1223 / V - Q3 dynamic stability.
(a) Beyond r_ex: u-dynamics (K_u/c^2) u_tt = K_u lap u - lam'(u) U_lam. About u = 1 (active, charge-free):
    s^2 (K_u/c^2) = (pi^2/2) U_lam(1) - K_u k^2  -> fastest growth at k = 0 (homogeneous retreat), no pattern selection.
(b) Charge channel inside the charge (lam slaved to the charge, u-relaxation ~ ell/c << dynamical times):
    s^2 = rho k^2 [ sig*^4 / (K_lam k^2) - 4 pi G (V_mu / k^2 + kappa lam^3) ]  (U_lamlam of the wall neglected)
    -> growth time of lam-rho co-clumping where a wall overlaps the charge (e.g. the receding wall of 1220).
"""
import numpy as np
from lib1223 import *
out = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
N = n_mw()
C_KMS = 299792.458
GYR = 3.0857e16 / 3.156e16          # 1 kpc/(km/s) in Gyr = 0.978
p("(a) charge-free active state beyond r_ex: growth rate s(k) = c sqrt[(pi^2/2) U_lam(1)/K_u - k^2]")
for r in [200, 300, 500]:
    q = G * N / r**2
    Ul1 = dPi(1) + V(q) / FOURPIG
    m2 = (np.pi**2 / 2) * Ul1 / KU
    p(f"   r = {r} kpc: s(0) = {C_KMS*np.sqrt(m2):.0f} km/s/kpc (e-fold {1/(C_KMS*np.sqrt(m2))*GYR*1e3:.2f} Myr), "
      f"unstable band k < {np.sqrt(m2):.4f} /kpc (lambda > {2*np.pi/np.sqrt(m2):.0f} kpc); max at k = 0")
p("   (with the Rayleigh damping of 1221 the ordering is unchanged: rate is monotone decreasing in k)")
r = np.linspace(170, 190, 4001); qL, ML, rhoL = law_profile(r); i = 2000
q0, rho0 = qL[i], rhoL[i]
p(f"\n(b) co-clumping where a wall overlaps the law charge (r = 180 kpc, rho = {rho0/RHOBAR:.0f} rhobar)")
for lam in [0.8, 0.9, 0.95, 0.99]:
    Klam = KU / (np.pi**2 * lam * (1 - lam))
    Vmu = lam * d2V(q0) - (1 - lam)**2
    ks = np.geomspace(1e-2, 1e2, 4000)
    s2 = rho0 * ks**2 * (SIGS**4 / (Klam * ks**2) - FOURPIG * (Vmu / ks**2 + KAPPA * lam**3))
    j = np.argmax(s2)
    s = np.sqrt(s2[j])
    p(f"   lam = {lam}: s_max = {s:.2f} km/s/kpc at k = {ks[j]:.2f}/kpc (period {2*np.pi/ks[j]:.1f} kpc); e-fold {GYR/s:.2f} Gyr; "
      f"plateau sqrt(rho sig*^4/K_lam) = {np.sqrt(rho0*SIGS**4/Klam):.2f}")
open(__file__.replace(".py", "_out.txt"), "w").write("\n".join(out) + "\n")
