#!/usr/bin/env python3
"""1145 E -- refined Milky Way scan: bar amplitude A, density bracket (round/sph),
two saturation mappings (R_sat = R_lin and R_sat = R_lin^0.7), interpolated SPARC cost (1092)."""
import sys, json, pickle, numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1145/E")
from e1145 import pr, torques
out = []
def P(s): print(s); out.append(s)
S = json.load(open("/home/claude/gkr/dossier_1092/E/e1092_summary.json"))
def sparc(form, k):
    key = "n=0" if form == "A" else "n=2"
    ks = np.array([0.0] + [float(x) for x in S[key]["T1"]]); ds = np.array([0.0] + [S[key]["T1"][x]["dchi2"] for x in S[key]["T1"]])
    if k <= 0: return 0.0
    # interpolate in log kappa between grid points (0 -> law alone, below 0.03 interpolate linearly in kappa)
    if k < 0.03: return ds[1] * k / 0.03
    return float(np.interp(np.log(k), np.log(ks[1:]), ds[1:]))
labs = ["E (Rd 2.4, Sthin 33, bulge 1.5e10)", "D (McKee, Rd 2.0, bulge 1.5e10)", "F (Rd 2.2, bulge 2e10)"]
grid = {"A": [0.1, 0.2, 0.3, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0], "B": [0.003, 0.005, 0.01, 0.015, 0.02, 0.03, 0.05, 0.1]}
P("Omdot (km/s/kpc/Gyr) = -(12.5 R_round + 7.5 R_sheet); 'lin' R = T/T0, 'sat' R = (T/T0)^0.7 ; window [-7.3,-1.7]")
for form in "AB":
    P(f"\nForm {form}  ({'kappa const' if form=='A' else 'kappa0 * U1pp^2'})   SPARC dchi2 vs law alone (1092 grid, interp)")
    for kap in grid[form]:
        cells = []
        for lab in labs:
            for use in ("round", "sph"):
                for Aamp in (0.01, 0.02, 0.03):
                    Tr0, _, Ts0, _ = torques(pr[lab], "A", 0.0, Aamp, use)
                    Tr, _, Ts, _ = torques(pr[lab], form, kap, Aamp, use)
                    Rr, Rs = Tr / Tr0, Ts / Ts0
                    cells.append((-(12.5 * Rr + 7.5 * Rs), -(12.5 * Rr ** 0.7 + 7.5 * Rs ** 0.7)))
        c = np.array(cells)
        # model E, round, A=0.02 is index 1 (lab0, round, A .02)
        P(f"  {kap:6.3f}: E/round/A.02 lin {c[1,0]:6.2f} sat {c[1,1]:6.2f} | all models lin [{c[:,0].min():6.2f},{c[:,0].max():6.2f}] sat [{c[:,1].min():6.2f},{c[:,1].max():6.2f}] | SPARC {sparc(form,kap):7.1f}")
open("out_e1145b.txt", "w").write("\n".join(out) + "\n")
