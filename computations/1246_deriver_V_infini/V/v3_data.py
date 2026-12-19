"""Q3 - Comparison of each candidate with V_inf = 16.5 km/s, with the LMC floor (1240) and with the optional
Aquarius ceiling (1237); z-dependence of each candidate against the v27 (V_inf constant)."""
import sys
import numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1246/V")
from lib1246 import *

out = []
p = out.append

p("== data window on V_inf (dossiers 1237, 1240; Read et al. 2017, 2019 checked online) ==")
for k in [0.07, 0.12, 0.20, 0.42, 1.0]:
    p(f"  k = K_u/K_v27 = {k:4.2f}: V_inf = {kms(V_inf(k*KU_V27)):5.2f} km/s ; ell = {ell_wall(k*KU_V27)/KPC:5.0f} kpc ; N = {N_sort(k*KU_V27):6.1f}")
p("  floor  : LMC dust in the MW domain, edge at r_J: k >= 0.12 (0.07-0.20) -> V_inf >= 5.8 (4.4-7.4) km/s [N, C; edge P]")
p("  ceiling: Aquarius (DDO 210) polarised as Read et al. class it: V_inf < V_inf,sp(Aqr) = 10.8 km/s [C], optional")
p("  Read et al. 2017 (MNRAS 467, 2019), table 2: lowest clean Vmax DDO 210 = 17.8 +- 9.5 km/s, CVnIdwA 22.4 +- 3.9 ;")
p("  rogue DDO 216 13.8 +- 5.0. The Hardy threshold of a cored halo is 1.3-1.6 V_inf (v1), so a polarised")
p("  DDO 210 needs V_inf <~ Vmax/1.3-1.6 ~ 11-14 km/s with Vmax central, unconstrained within its error.")

cands = [
    ("a1 son de cohesion a rho_nais", np.sqrt(KAPPA) * omega_J(), "H"),
    ("a2/b1 a0/omega_J (borne superieure)", A0 / omega_J(), "1/H"),
    ("a3 sigma*", SIGS, "0"),
    ("d1 pas de grumeaux (paroi VL)", SIGS / np.sqrt(8 * Vpp(0.046)), "0"),
    ("d1 pas de grumeaux (naine, q = 0.13 a0)", SIGS / np.sqrt(8 * Vpp(0.13)), "0"),
    ("d2 (a0^2 kappa)^1/4 [dim.]", (A0**2 * KAPPA)**0.25, "0"),
    ("d2/2 [coincidence]", (A0**2 * KAPPA)**0.25 / 2, "0"),
    ("d5a c sqrt(lkh)/(10 pi) [coincidence]", C * np.sqrt(LKH) / (10 * np.pi), "0"),
    ("d5b sqrt(27 kappa/2) a0/sigma* [1233]", np.sqrt(13.5 * KAPPA) * A0 / SIGS, "0"),
]
p("\n== candidates against the targets ==")
p(f"{'candidate':42s} {'V (km/s)':>10s} {'/16.5':>8s}  in [5.8, 10.8]?  >= 5.8?   z-law")
for name, v, zl in cands:
    inwin = "yes" if V_LMC_MIN <= v <= V_AQR_MAX else "no"
    ge = "yes" if v >= V_LMC_MIN else "no"
    zs = {"H": "~ H(z)", "1/H": "~ 1/H(z)", "0": "const"}[zl]
    p(f"{name:42s} {kms(v):10.4g} {v/V_TARGET:8.3g}  {inwin:15s}  {ge:7s}  {zs}")
p("  -> no candidate DERIVED from the action falls within a factor 2 of 16.5 km/s or in the data window;")
p("     the three that hit 16.5 km/s to 1 % are posed combinations (coincidences, Q4).")

p("\n== z-dependence ==")
p("  z    E(z)   v27 V_inf   a0/omega_J (km/s)   sqrt(kappa) omega_J (km/s)   ell (kpc, v27)   r_birth(V_inf) (kpc)")
for z in [0, 0.5, 1, 2, 3, 6]:
    H = Hz(z)
    p(f"  {z:3.1f}  {Ez(z):5.2f}   {kms(V_inf(KU_V27)):6.2f}      {kms(A0/omega_J(H)):9.0f}          {kms(np.sqrt(KAPPA)*omega_J(H)):9.4f}              {ell_wall(KU_V27, H)/KPC:6.1f}          {V_inf(KU_V27)/omega_J(H)/KPC:6.1f}")
p("  v27: V_inf constant; its effective threshold rises only through ln(r_birth/r_c) (v1: +4 % at z = 1, +11 % at z = 3")
p("  at fixed r_c = 0.3 kpc), i.e. through halo concentration for autosimilar halos.")
p("  Any criterion built on rho_birth(z) with a fixed length scales as H(z): x1.8 at z = 1, x3.0 at z = 2, x10 at z = 6.")
p("  Observable in principle (fraction of law-following dwarfs vs z); no data today at V ~ 10-20 km/s beyond z ~ 0.")

open("/home/claude/gkr/dossier_1246/V/v3_data_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
