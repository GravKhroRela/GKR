#!/usr/bin/env python3
"""1145 E -- Milky Way scan with the regularised (finite-width) resonant torque."""
import sys, json, numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1145/E")
from e1145 import pr
from lib_smooth import torque_smooth, Vpp
from e1145b import sparc
OMP, RCR, VC = 35.5, 6.6, 229.0
out = []
def P(s): print(s); out.append(s)
labs = ["E (Rd 2.4, Sthin 33, bulge 1.5e10)", "D (McKee, Rd 2.0, bulge 1.5e10)", "F (Rd 2.2, bulge 2e10)"]
def keff(p, form, k): return k*np.ones_like(p["q"]) if form == "A" else k*(1+Vpp(p["q"]))**2
def T(p, form, k, A, use, wid):
    rho = p["rho_round"] if use == "round" else p["rho_sph"]
    return torque_smooth(p["r"], p["q"], rho, p["Sigma_layer"], p["rho_c_mid"], OMP, A*VC**2/2, RCR, keff(p, form, k), wid)
grid = {"A": [0.1, 0.3, 0.5, 1.0, 2.0, 3.0, 5.0], "B": [0.003, 0.005, 0.01, 0.02, 0.03, 0.05, 0.1, 0.3]}
P("Regularised torque (Gaussian width wid km/s/kpc). Omdot = -(12.5 R_round + 7.5 R_sheet), lin and sat (R^0.7)")
for wid in (1.5, 3.0, 6.0):
    P(f"\n=== width {wid} ===")
    for form in "AB":
        for k in grid[form]:
            cells = []
            for lab in labs:
                for use in ("round", "sph"):
                    for A in (0.01, 0.02, 0.03):
                        Tr0, Ts0 = T(pr[lab], "A", 0.0, A, use, wid)
                        Tr, Ts = T(pr[lab], form, k, A, use, wid)
                        Rr, Rs = Tr/Tr0, Ts/Ts0
                        cells.append((-(12.5*Rr+7.5*Rs), -(12.5*Rr**0.7+7.5*Rs**0.7), Rr, Rs))
            c = np.array(cells)
            P(f"  {form} {k:6.3f}: E/round/A.02 R_round {c[1,2]:.3f} R_sheet {c[1,3]:.3f} lin {c[1,0]:6.2f} sat {c[1,1]:6.2f} | all lin [{c[:,0].min():6.2f},{c[:,0].max():6.2f}] sat [{c[:,1].min():6.2f},{c[:,1].max():6.2f}] | SPARC {sparc(form,k):7.1f}")
open("out_e1145c.txt", "w").write("\n".join(out) + "\n")
