"""1220 / V - Q3: the race. (A) can the region abandoned by the recoil re-polarise?  (B) upper bound on any outward
push on a wall at R >= r_ex (dust gain at full, unrarefied density + accretion momentum with the favourable sign)
against the 1216 pressure;  (C) virial condition for any bounded (quasi-periodic) regime;  (D) end state.
MW: Hernquist 6e10/3 kpc, labelled inventory M_c = M_law(180 kpc) = 1.214e12.
"""
import numpy as np
from lib1220 import *

g = SAMPLE[2]
Mc = g.Mc
KMS_GYR = 1.0227

print("=== (A) abandoned region (between the receding shell R(t) and r_ex), MW; densities in units of rhobar_c = %.1f ===" % RHOBAR_C)
print("  thresholds with the host field q = G M_c / r^2 (all labelled charge inside r after the sweep), z = 0")
print("    r(kpc) | q/a0   | ret   coex   birth (host cost) | birth (no cost) | labelled | accreted dust (stream) | inherited NFW dust 1.0/1.2/1.5e12")
for r in [60.0, 100.0, 140.0, 163.0, 180.0, 250.0, 300.0]:
    q = G * Mc / r**2
    th = [rho_ret(q) / RHOBAR_C, rho_coex(q) / RHOBAR_C, rho_birth(q) / RHOBAR_C]
    acc = [(1 - FB) * Mdot_F10(M, 0.0, k) / (4 * np.pi * r**2 * np.sqrt(2) * g.Vf * KMS_GYR) / RHOBAR_C
           for M, k in [(1.0e12, "median"), (1.5e12, "mean")]]
    nfw = [NFW(M).rho_c(r) / RHOBAR_C for M in [1.0e12, 1.2e12, 1.5e12]]
    print(f"    {r:5.0f}  | {q/A0:.4f} | {th[0]:6.1f} {th[1]:6.1f} {th[2]:7.1f}        |  {25.1:6.1f}         |   0.0    |   {acc[0]:5.1f} - {acc[1]:5.1f}"
          f"         | {nfw[0]:6.1f} {nfw[1]:6.1f} {nfw[2]:6.1f}")
print("  (stream estimate rho = Mdot_c / (4 pi r^2 sqrt2 V_f), Fakhouri+2010 median 1e12 to mean 1.5e12; NFW dust counts the whole"
      " inherited charge as unlabelled dust, which double-counts the labelled inventory: generous upper bound)")

print("\n=== (B) upper bound on the outward push on a wall with inner edge R >= r_ex (L1 reading, dust at full density) ===")
print("  P_dust = sig*^2 int rho_d |lam'| dr (rho_d unrarefied: the most a moving wall can get, rho F(v) <= sig*^2 rho)")
print("  P_acc  = sig*^2 int 2 rho_stream |lam'| dr, rho_stream = Mdot_c/(4 pi r^2 sqrt2 V_f) (in + out, mean Fakhouri), on top of the NFW dust")
worst = 0.0
for M in [1.0e12, 1.2e12, 1.5e12]:
    H = NFW(M)
    Macc = (1 - FB) * Mdot_F10(M, 0.0, "mean") * GYR
    print(f"  --- NFW dust M200 = {M:.1e} ---")
    print("      R    w  |  F (PI0)  P_dust  P_acc  | (P_dust+P_acc)/F")
    for R in [180.0, 200.0, 250.0, 300.0, 400.0]:
        for w in [25.0, 100.0, 300.0, 600.0]:
            F = F_wall(g, R, Mc, w)[0]
            t = (np.arange(4000) + 0.5) / 4000
            r = R + w * t
            sp = 30 * t**2 * (1 - t)**2 / w
            u = 1 - t**3 * (10 - 15 * t + 6 * t**2)
            lamp = (np.pi / 2) * np.sin(np.pi * u) * sp
            Pd = SIGS**2 * np.sum(H.rho_c(r) * lamp) * (w / 4000)
            Pa = SIGS**2 * np.sum(2 * Macc / (4 * np.pi * r**2 * np.sqrt(2) * g.Vf) * lamp) * (w / len(t))   # in+out stream, F(v) <= sig*^2
            ratio = (Pd + Pa) / F
            worst = max(worst, ratio)
            print(f"    {R:5.0f} {w:4.0f} | {F/PI0:7.2f} {Pd/PI0:7.2f} {Pa/PI0:6.3f}  |  {ratio:.3f}")
print(f"  maximum ratio over all cases = {worst:.3f}  (< 1: no wall at R >= r_ex can be held, even transiently, by dust or accretion)")

print("\n=== (C) virial condition for any bounded regime (oscillating or alternating wall) ===")
print("  d^2I/dt^2 / 2 = 2T - 4 pi R^3 F_net  => <2T> = 4 pi R^3 <F_net>;  sigma_1D^2 = 2T / (3 M_c);  law needs sigma_p < 0.12 V_c")
for Fn in [1.6, 1.83, 4.44, 5.36, 17.3]:
    T2 = 4 * np.pi * g.rex**3 * Fn * PI0 / Mc
    s1 = np.sqrt(T2 / 3)
    print(f"  F_net = {Fn:5.2f} PI0 at r_ex: <2T>/M_c = {T2:7.0f} (km/s)^2 -> sigma_1D = {s1:5.1f} km/s = {s1/g.Vf:.2f} V_f"
          f" (bound 0.12 V_f = {0.12*g.Vf:.0f} km/s: factor {(s1/(0.12*g.Vf))**2:.1f} in energy)")

print("\n=== (D) end state and the race in numbers (MW) ===")
Ra = np.sqrt(G * Mc / A0)
print(f"  area-law shell R_area = {Ra:.1f} kpc; with continued accretion (labelled at crossing) dR_area/dt = R Mdot/(2 M) ="
      f" {Ra * 4.75e10 / (2 * Mc):.2f} kpc/Gyr")
print(f"  bump just outside the end shell: V_c/V_f = {np.sqrt(G*(g.Mbar(Ra)+Mc)/Ra)/g.Vf:.2f}; Keplerian beyond; V(300 kpc)/V_f = "
      f"{np.sqrt(G*(g.Mb+Mc)/300)/g.Vf:.2f}")
