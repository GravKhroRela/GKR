"""Q4 - thermal obstacle. The push and the heating are the same exchange.
Static wall: heating power per unit area H = j sig*^2 = P * vbar, vbar = (v_in + v0)/2 >= sig*/sqrt2.
(1) heat that a held wall injects per Gyr vs the whole thermal budget the law tolerates (tau < 0.03);
(2) tau of the accreted charge; wall speed that would be needed to take the energy instead;
(3) the three fates of the accreted charge: labelled and kept (hot), unlabelled and kept (unsupported mass),
    or sent back out (evaporation / through-flow): inventory left.
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1231/V")
import numpy as np
from scipy.optimize import brentq
from lib1231 import G, A0, PI0, SIGS, FB, NFW, Mdot_F10, v_infall, dv_step, GYR, N_MW, REX

Mb = 6e10
Vf = (G * Mb * A0)**0.25
print(f"MW: M_b = {Mb:.1e}, V_f = {Vf:.1f} km/s, labelled inventory N(<r_ex=180) = {N_MW:.3e} Msun")
tau_max = 0.03
e_tol = 1.5 * tau_max * Vf**2 / 2           # specific thermal energy (3/2) sigma_p^2 with sigma_p^2 = tau V^2/2
E_tol = N_MW * e_tol
print(f"tolerated specific thermal energy (tau<0.03): {e_tol:.0f} (km/s)^2 ; whole inventory: E_tol = {E_tol:.2e} Msun (km/s)^2")

H = NFW(1.2e12)
print("\n(1) heat injected by a static wall that is HELD (push = deficit), per Gyr, vs E_tol")
for R, F in [(300, 3.99), (300, 12.2), (400, 2.19), (550, 1.32), (480, 1.83)]:
    v0 = v_infall(H, R)
    vbar = SIGS**2 / dv_step(v0)
    Hpow = F * PI0 * 4 * np.pi * R**2 * vbar * GYR      # Msun (km/s)^2 per Gyr
    print(f"  R={R:3d} kpc, F={F:5.2f} PI0, v0={v0:5.1f}, vbar={vbar:5.1f}: heat = {Hpow:.2e} /Gyr = {Hpow/E_tol:6.0f} E_tol per Gyr"
          f" (E_tol exceeded in {E_tol/Hpow*1e3:5.1f} Myr)")

print("\n(2) tau of the accreted charge, tau = 4 KE / (3 V^2), KE >= v0^2/2 + sig*^2 (static wall)")
for R in (220, 300, 400, 550):
    v0 = v_infall(H, R)
    KE = v0**2 / 2 + SIGS**2
    print(f"  R={R}: v0={v0:5.1f}, KE={KE:7.0f}, tau = {4*KE/(3*Vf**2):5.2f} (only the step: {4*SIGS**2/(3*Vf**2):4.2f}); must remove {1-e_tol/KE:.4f} of it")
print("  wall speed w (outward) for the charge to keep only e_tol after crossing  [KE_lab = v0^2/2 + sig*^2 - w dv(v0+w)]:")
for R in (300, 400, 550):
    v0 = v_infall(H, R)
    f = lambda w: v0**2 / 2 + SIGS**2 - w * dv_step(v0 + w) - e_tol
    try:
        w = brentq(f, 0, 1e6)
        print(f"  R={R}: w = {w:.0f} km/s (domain growing at {w*GYR:.0f} kpc/Gyr: not a held wall)")
    except ValueError:
        wmax = np.linspace(0, 5e4, 200001)
        print(f"  R={R}: no solution; min KE_lab over w = {np.min(v0**2/2 + SIGS**2 - wmax*dv_step(v0+wmax)):.0f} (km/s)^2 "
              f"(limit w -> inf: v0^2/2 + sig*^2 - sig*^2 = v0^2/2 = {v0**2/2:.0f}) > e_tol = {e_tol:.0f}")

print("\n(3) fates of the accreted charge (real Mdot: Fakhouri mean/median, 1.2e12; upper values)")
for kind in ("median", "mean"):
    Mc = (1 - FB) * Mdot_F10(1.2e12, kind)
    v0 = v_infall(H, 300.)
    heat = Mc * (v0**2 / 2 + SIGS**2)
    print(f"  {kind}: Mdot_c = {Mc:.2e}/Gyr ; (alpha) labelled and kept: heat {heat:.2e}/Gyr -> inventory beyond tau=0.03 in {E_tol/heat*1e3:.0f} Myr")
    print(f"         (beta) unlabelled and kept: {Mc*10:.1e} Msun of unsupported hot dust in 10 Gyr = {Mc*10/Mb:.1f} M_b inside the domain")
    print(f"         (gamma) sent back out: evaporated mass >= heat / sig*^2 = {heat/SIGS**2:.2e}/Gyr >= Mdot_c ({heat/SIGS**2/Mc:.2f} x): net gain <= 0")
for fbirth in (0.01, 0.25):
    print(f"  inventory reduced to the birth charge ({fbirth:.0%}): flat-law charge M_c(<r) ~ V_f^2 r/G -> r_ex' ~ {fbirth*REX:.0f} kpc (vs 180)")
