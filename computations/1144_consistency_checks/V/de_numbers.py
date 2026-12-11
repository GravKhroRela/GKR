"""Dossier 1144 / V, points D and E: numbers."""
import numpy as np
# ---- D1: alpha_1 = -4 alpha vs Shao & Wex 2012 (95 %): -0.4 (+3.7 / -3.1) e-5 -> [-3.5e-5, +3.3e-5]
lo, hi = (-0.4 - 3.1) * 1e-5, (-0.4 + 3.7) * 1e-5
for a in (3e-6, 6e-6):
    print(f"alpha = {a:.0e}: alpha1 = {-4*a:.2e}, inside [{lo:.1e}, {hi:.1e}]: {lo <= -4*a <= hi}; margin |a1|/|lo| = {4*a/abs(lo):.2f}")
print(f"alpha_1 bound alone -> alpha < {abs(lo)/4:.2e}")
# ---- D2: solar-system charge density
MSUN_PC3 = 1.98847e30 / (3.08568e16)**3        # kg/m^3 per Msun/pc^3
GEV_CM3 = 1.78266e-27 / 1e-6                    # kg/m^3 per GeV/cm^3
G = 6.674e-11; AU = 1.496e11
nu_sun = 1.61                                   # 1113: law at R0 with V_c = 229 km/s
rho_b0 = (0.084, 0.10)                          # Msun/pc^3, local baryonic midplane density (McKee+15 ; Holmberg-Flynn)
Sig_layer = (21.0, 27.0)                        # Msun/pc^2, 1113
h_layer = (0.25, 0.35)                          # kpc, layer half-thickness ~ disk broadened by cohesion
rho_round = 0.008                               # Msun/pc^3 round (halo-like) part of the phantom density near R0
est = []
for S in Sig_layer:
    for h in h_layer:
        est.append(S / (2 * h * 1e3) + rho_round)
est += [(nu_sun - 1) * r + rho_round for r in rho_b0]
rmin, rmax = min(est), max(est)
print(f"\nlocal charge density (layer + round part): {rmin:.3f}-{rmax:.3f} Msun/pc^3 = "
      f"{rmin*MSUN_PC3:.1e}-{rmax*MSUN_PC3:.1e} kg/m^3 = {rmin*MSUN_PC3/GEV_CM3:.1f}-{rmax*MSUN_PC3/GEV_CM3:.1f} GeV/cm^3")
rho = rmax * MSUN_PC3
for name, r in [("Earth", 1.0), ("Mars", 1.52), ("Saturn", 9.54)]:
    a_extra = 4 * np.pi / 3 * G * rho * r * AU
    print(f"  extra radial acceleration at {name:6s} ((4pi/3) G rho r): {a_extra:.1e} m/s^2")
# planetary bounds: Pitjev & Pitjeva 2013: rho_dm < 1.1e-20 g/cm^3 (Saturn orbit); 1.4e-20 (Mars)
for lab, b in [("Pitjev-Pitjeva 2013 (Saturn)", 1.1e-20 * 1e3), ("Pitjev-Pitjeva 2013 (Mars)", 1.4e-20 * 1e3)]:
    print(f"  {lab}: bound {b:.1e} kg/m^3 -> margin {b/rho:.0f}")
# gravitational focusing of a charge at rest in the Galactic frame (Sun moves at ~V_c relative to it)
vrel = 229e3; vesc1 = 42.1e3
print(f"  focusing factor at 1 AU: 1 + vesc^2/v^2 = {1 + vesc1**2/vrel**2:.3f}")
# ---- D3: wide binaries -- uniform charge background vs Newtonian pull
for s_pc in (0.01, 0.05, 0.1):
    frac = (4 * np.pi / 3) * rmax * s_pc**3 / 1.5
    print(f"wide binary s = {s_pc} pc, M = 1.5 Msun: (4pi/3) rho s^3 / M = {frac:.1e}  (tidal-like, absorbed in Galactic tide)")
# ---- E: gradient length of the state field at cosmic-web densities
Gk = 4.30091e-6; SIGS = 248.0; RHOBAR = 0.12 * 277.5; KU = 6.1e12
print()
for d in (5, 8, 12.55, 25.1):
    l = np.sqrt(KU / (d * RHOBAR * SIGS**2))
    print(f"E: l_K = sqrt(K_u/(rho sigma*^2)) at {d:5.2f} rhobar = {l/1e3:.2f} Mpc")
# thresholds vs z (alpha = 3e-6): coexistence = (1/2) E^2/(0.0399 (1+z)^3)
Om, OL = 0.315, 0.685
for z in (0, 0.5, 1, 1.5, 2, 3):
    E2 = Om * (1 + z)**3 + OL
    birth = E2 / (0.0399 * (1 + z)**3)
    print(f"  z={z}: birth {birth:5.2f}, coexistence {birth/2:5.2f} rhobar (alpha=3e-6); alpha for coexistence >= 5: {3e-6*5/(birth/2):.2e}, >= 8: {3e-6*8/(birth/2):.2e}")
