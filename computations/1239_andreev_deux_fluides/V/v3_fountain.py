"""Q3 - two fluids (Landau-Tisza) and the fountain effect at the GKR wall.
(a) H. London: dP/dT = rho s at equal chemical potential; for an ideal Bose gas below T_c, P = P_T(T) only, so the
    fountain pressure is exactly the jump of the normal-component pressure.
(b) normal-component pressure vs m and temperature; what it takes to reach the deficit.
(c) any pressure carrier: P <= rho sigma^2 ; confined by the step only if sigma <~ sig* -> minimal density and mass.
(d) whole lens mass as a hot isothermal gas (SIS): P = V_f^4 / (8 pi G R^2).
(e) the hot carrier inside the zone of the law (SPARC, tau < 0.03) ; (f) condensate contact pressure ;
(g) Pi0 in baryonic units (baryons do not read lambda) ; (h) evaporation of a carrier held by the step.
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1239/V")
import numpy as np
from lib1239 import (G, PI0, SIGS, RHOCRIT0, N_MW, VF_MW, Mb_MW, bose_normal, P_UNIT, KB, GYR, NFW, phi_nfw, ZETA32, ZETA52)

s2 = SIGS**2
print(f"PI0 = {PI0:.3e} Msun (km/s)^2/kpc^3 = {PI0*P_UNIT:.3e} J/m^3 ; sig* = {SIGS} km/s ; rho_crit = {RHOCRIT0:.1f} Msun/kpc^3")
print(f"PI0/sig*^2 = {PI0/s2:.1f} Msun/kpc^3 = {PI0/s2/RHOCRIT0:.2f} rho_crit")

print("\n=== (a) London's relation for the ideal Bose gas (below T_c) ===")
for m in (1e-2, 1.0):
    for sig in (100.0, 200.0):
        rn, P, sT = bose_normal(m, sig)
        d = 1e-4
        _, Pp, _ = bose_normal(m, sig * np.sqrt(1 + d)); _, Pm, _ = bose_normal(m, sig * np.sqrt(1 - d))
        dPdT_T = (Pp - Pm) / (2 * d)                 # T dP/dT
        print(f" m={m:5.2f} eV sigT={sig:5.0f}: rho_n={rn:.3e}  P_T={P:.3e}  T dP/dT={dPdT_T:.4e}  T*s_vol={sT:.4e}"
              f"  ratio={dPdT_T/sT:.6f} ; P_T/(rho_n sigT^2) = {P/(rn*sig**2):.4f} (zeta(5/2)/zeta(3/2) = {ZETA52/ZETA32:.4f})")
print(" => at fixed mu: dP = s_vol dT (London) ; integrated: Delta P = P_T(T_in) - P_T(T_out), independent of the total density")

print("\n=== (b) normal-component pressure in the mass window (Msun (km/s)^2/kpc^3 and PI0) ===")
for m in (6e-3, 1.2e-2, 0.3, 1.8, 4.5):
    row = []
    for sig in (100.0, 200.0, 248.0):
        rn, P, _ = bose_normal(m, sig)
        row.append(f"sig={sig:3.0f}: P_T={P/PI0:.1e} PI0, rho_n={rn:.1e}")
    print(f" m={m:6.3f} eV | " + " | ".join(row))
print(" mass m needed for P_T = F PI0 (degenerate normal component), and the normal density it implies:")
for F in (0.9, 1.6, 3.7, 15.0):
    for sig in (100.0, 200.0, 248.0):
        rn1, P1, _ = bose_normal(1.0, sig)
        m = (F * PI0 / P1)**0.25                         # P_T ~ m^4 sig^5 at fixed sig
        rn, P, _ = bose_normal(m, sig)
        print(f"  F={F:5.1f}  sigT={sig:3.0f}: m c^2 = {m:5.2f} eV, rho_n = {rn:.2e} Msun/kpc^3 = {rn/RHOCRIT0:6.1f} rho_crit")

print("\n=== (c) minimal mass of the carrier (any fluid that reads lambda), Milky Way ===")
cases = [(250.0, 15.0, "trial, wall at 230-300 (v27)"), (300.0, 3.7, "stationary, 1234"), (500.0, 1.6, "broad wall, v27"),
         (700.0, 0.9, "stationary large wall, 1234")]
print(" R(kpc)  F(PI0)  sig(km/s)  rho_min(Msun/kpc^3)  [rho_crit]   M uniform(<R)   M isothermal r^-2 (<R)   M_lens(<R)=V_f^2R/G")
for R, F, lab in cases:
    Mlens = VF_MW**2 * R / G
    for sig in (VF_MW / np.sqrt(2), 200.0, SIGS):
        rho = F * PI0 / sig**2
        Mu = rho * 4 / 3 * np.pi * R**3
        Mi = rho * 4 * np.pi * R**3
        print(f" {R:5.0f}  {F:5.1f}   {sig:6.1f}     {rho:9.3e}  [{rho/RHOCRIT0:6.1f}]   {Mu:9.2e}       {Mi:9.2e}             {Mlens:.2e}   ({lab})")
print(f" (labelled inventory of the law N(<180) = {N_MW:.2e} ; M_b = {Mb_MW:.0e})")

print("\n=== (d) upper bound: whole lens mass as one isothermal gas, sigma^2 = V_f^2/2 (tau = 1): P = V_f^4/(8 pi G R^2) ===")
for R, F, lab in cases:
    P = VF_MW**4 / (8 * np.pi * G * R**2)
    print(f"  R={R:4.0f}: P_SIS = {P/PI0:5.2f} PI0 vs deficit {F:5.1f} ({lab}) ; held by the step at sig*: sig*^2 rho_SIS = {s2*VF_MW**2/(4*np.pi*G*R**2)/PI0:5.2f} PI0")

print("\n=== (e) the carrier inside the zone of the law ===")
# hot isothermal carrier normalised to give F PI0 at the wall R, profile r^-2, sigma = 200: mass inside SPARC radius
for R, F, lab in cases:
    sig = 200.0
    rhoR = F * PI0 / sig**2
    M75 = 4 * np.pi * rhoR * R**2 * 75.0
    M180 = 4 * np.pi * rhoR * R**2 * 180.0
    print(f"  wall R={R:4.0f}, F={F:4.1f}: r^-2 carrier at sigma=200 holds M(<75 kpc)={M75:.2e} = {M75/Mb_MW:5.1f} M_b ; M(<180)={M180:.2e}")
# uniform normal component (T uniform below T_c): pressure fraction of the law charge at r
print("  uniform normal component (degenerate zone): no force inside (uniform P), but its mass fraction of the law charge:")
for F in (0.9, 1.6, 3.7):
    rn = F * PI0 / (0.513 * 200.0**2)
    for r in (75.0, 180.0):
        rho_law = VF_MW**2 / (4 * np.pi * G * r**2)
        print(f"   F={F:3.1f}: rho_n = {rn:.2e} ; at r={r:5.0f} the law charge is ~{rho_law:.2e} -> f_n = {rn/rho_law:.2f}")

print("\n=== (f) pressure of the condensate itself (contact g_c n^2/2 = 2 pi G kappa lam^3 rho^2) ===")
for rho in (1.73e4, 1e5, 1e6):
    P = 2 * np.pi * G * 0.1 * rho**2
    print(f"  rho = {rho:.2e}: P_contact = {P:.2e} = {P/PI0:.1e} PI0")

print("\n=== (g) PI0 in baryonic units (baryons do not read lambda: their pressure does not act on the wall) ===")
print(f"  PI0 / k_B = {PI0*P_UNIT/KB*1e-6:.0f} K cm^-3")

print("\n=== (h) a carrier held only by the step leaks over it: evaporation time t ~ (R/3 sigma) exp(sig*^2/sigma^2) ===")
for R in (300.0, 500.0):
    for sig in (100.0, 150.0, 200.0, 248.0):
        t = R / (3 * sig) * np.exp(s2 / sig**2) / GYR
        print(f"  R={R:4.0f}, sigma={sig:4.0f}: t_ev ~ {t:8.2f} Gyr")
