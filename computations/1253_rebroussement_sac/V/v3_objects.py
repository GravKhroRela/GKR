"""Dossier 1253 - verifier V - Q3: the trapped-dust 'bag' for all objects (scaling, calibrated on the MW shell runs).

Bag pressure (shell runs v2: P = 0.55-0.66 x M_trap sig*^2 / (2 pi R_h^3), R_h = mid-wall)  [Ca, calibration]:
    P = c_b * phi * M200m * sig*^2 / (2 pi R_h^3),  c_b = 0.6,  phi = unlabelled (trapped) fraction of M200m.
Deficit of a wall beyond r_ex:  F = Pi0/2 + B + C,  B = 2 K_u int u'^2/r dr (geometry of lib1230.step_fields),
    C ~ U1(q_out)/4piG with q_out = G N / (r0+w)^2 (labelled field at the outer edge; small beyond r_ex).
Wall shape fixed to the MW case 410+300 (w = 0.73 r0) or 300+300 (w = r0).
Equilibrium: P(R_h) = F(R_h) solved for R_h; compared with R_sp (More+15) and with r_ex.
phi: 0.2 / 0.33 (rule 3'' n = 2 to 3, v2c), 0.6 (n = 4), 0.9 (no rule 3: law lost).
Run: python3 -I -B v3_objects.py > v3_objects_out.txt
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1253/V')

import numpy as np
from scipy.optimize import brentq
from lib1253 import rsp_over_r200m, m200m_from_m200c, gamma_F10
from lib1229 import G, A0, SIGS, PI0, KU, U1, FOURPIG
from lib1230 import step_fields

CB = 0.6


def B_of(r0, w, K):
    r = np.linspace(r0, r0 + w, 4001)
    _, u, up, _ = step_fields(r, r0, w)
    return np.trapezoid(2 * K * up**2 / r, r)


def F_of(r0, w, K, N):
    qo = G * N / (r0 + w)**2
    return PI0 / 2 + B_of(r0, w, K) + U1(qo) / FOURPIG


def P_bag(Rh, phi, M):
    return CB * phi * M * SIGS**2 / (2 * np.pi * Rh**3)


objs = [("MW 1.2e12", 1.2e12), ("MW 1.0e12", 1.0e12), ("M33-like 4.3e11", 4.3e11), ("M33-like 2.5e11", 2.5e11),
        ("LMC-like 1.4e11", 1.4e11), ("NGC2366 2.4e10", 2.4e10), ("DDO154 1.26e10", 1.26e10), ("halo 1e10", 1e10),
        ("WLM 8.3e9", 8.3e9), ("CVnIdwA 1.7e9", 1.7e9), ("Aquarius 6.8e8", 6.8e8), ("group 1.2e13", 1.2e13)]

print("Check of the calibration on the MW runs (phi from v2c): F computed here vs lib1250 for 410+300, k=0.3:",
      f"{F_of(410, 300, 0.3*KU, 1.2e12)/PI0:.2f} Pi0 (lib1250: 1.16-1.18)")
for shape, ratio in [("w = 0.73 r0 (410+300 shape)", 0.73), ("w = r0 (300+300 shape)", 1.0)]:
    print(f"\n=== wall shape {shape} ; equilibrium mid-wall radius R_h (inner edge r0, outer edge r0+w) ===")
    for k in [0.125, 0.3]:
        K = k * KU
        print(f" --- k = {k} ---")
        print(f" {'object':18s} {'R200m':>6s} {'R_sp':>9s} | " + " | ".join(f"phi={p}: r0-out (R_h/R_sp)" for p in [0.2, 0.33, 0.6, 0.9]))
        for name, M in objs:
            M200m, R200m, R200c, c = m200m_from_m200c(M)
            Rsp = rsp_over_r200m(gamma_F10(M, 0, "median")) * R200m
            Rsp2 = rsp_over_r200m(gamma_F10(M, 0, "mean")) * R200m
            N = 0.84 * M200m                     # labelled inventory (order of magnitude; only enters C)
            cells = []
            for phi in [0.2, 0.33, 0.6, 0.9]:
                def f(Rh):
                    r0 = Rh / (1 + ratio / 2); w = ratio * r0
                    return P_bag(Rh, phi, M200m) - F_of(r0, w, K, (1 - phi) * N)
                try:
                    Rh = brentq(f, 0.05 * R200m, 20 * R200m)
                    r0 = Rh / (1 + ratio / 2); w = ratio * r0
                    cells.append(f"{r0:5.0f}-{r0+w:5.0f} ({Rh/Rsp:4.2f})")
                except ValueError:
                    cells.append(f"{'none':>19s}")
            print(f" {name:18s} {R200m:6.0f} {Rsp2:4.0f}-{Rsp:4.0f} | " + " | ".join(cells))

print("\n=== Ratio P_bag/F for a wall whose outer edge sits at R_sp (median Gamma), phi = 0.33, shape 410+300 ===")
for k in [0.125, 0.3, 0.42]:
    K = k * KU
    line = []
    for name, M in objs:
        M200m, R200m, R200c, c = m200m_from_m200c(M)
        Rsp = rsp_over_r200m(gamma_F10(M, 0, "median")) * R200m
        r0 = Rsp / 1.73; w = 0.73 * r0; Rh = r0 + w / 2
        line.append(f"{name.split()[0]}:{P_bag(Rh, 0.33, M200m)/F_of(r0, w, K, 0.56*M200m):.2f}")
    print(f" k={k}: " + "  ".join(line))
print("\nScaling: P_bag/Pi0 depends on phi and R_h/R200m only (self-similar), B/Pi0 ~ (ell/R)^2 grows for small objects.")
