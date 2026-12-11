#!/usr/bin/env python3
"""1145 E -- Q3: braking factor F = eta_GKR/eta_halo(same density) for the 1115 family of barred
discs, with stiff cohesion. eta_GKR(kappa) = eta_GKR(0) * Rtot, Rtot = 0.62 R_round + 0.38 R_sheet
(lin) or with R^0.7 (sat); R from the regularised resonant torque (width 3 km/s/kpc).
Midplane charge density rho_mid = rho_round + Sigma_L/(2h), h = 0.15 kpc (calibrated on the MW profiles)."""
import sys, pickle, numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1145/E")
from lib_smooth import torque_smooth, Vpp, A0
GYR = 1.0227
fam = pickle.load(open("/home/claude/gkr/dossier_1115/V/family.pkl", "rb"))
# (Md, g/a0, f_ph, eta_GKR, eta_halo, Om_end) from 1115 V q3_scaling.py
tab = {2e9: (0.31, 0.0488, 0.0104, 15.07), 5e9: (0.54, 0.0388, 0.0070, 19.75), 1e10: (0.83, 0.0281, 0.0072, 24.55),
       2e10: (1.32, 0.0263, 0.0050, 30.94), 4e10: (2.18, 0.0194, 0.0037, 39.67), 7e10: (3.35, 0.0123, 0.0044, 49.21),
       1.2e11: (5.22, 0.0081, 0.0022, 61.39)}
out = []
def P(s): print(s); out.append(s)
cases = [("A", 0.1), ("A", 0.5), ("A", 1.0), ("A", 2.0), ("B", 0.01), ("B", 0.03), ("B", 0.05), ("B", 0.1)]
P("g/a0  q/a0(RCR) U1''(RCR) | " + " | ".join(f"{f}{k}: F_lin F_sat R5" for f, k in cases))
res = {}
for key, m in fam.items():
    Md = m["Md"]; g, eG, eH, Om0 = tab[Md]
    r = m["r"]; RCR = m["RCR"]; Vc = np.interp(RCR, r, m["Vc"]); Om = Vc / RCR; K = 0.02 * Vc ** 2 / 2
    rho_mid = m["rho_round"] + np.maximum(m["Sigma_layer"], 0) / (2 * 0.15)
    sel = (r >= 0.25) & (r <= 20)
    args = (r[sel], m["q"][sel], m["rho_round"][sel], m["Sigma_layer"][sel], rho_mid[sel], Om, K, RCR)
    Tr0, Ts0 = torque_smooth(*args, kap_eff=np.zeros(sel.sum()), wid=3.0)
    qR = np.interp(RCR, r, m["q"])
    row = [f"{g:4.2f}  {qR/A0:.3f}     {1+Vpp(qR):5.2f}   "]
    for f, k in cases:
        ke = k * np.ones(sel.sum()) if f == "A" else k * (1 + Vpp(m["q"][sel])) ** 2
        Tr, Ts = torque_smooth(*args, kap_eff=ke, wid=3.0)
        Rr, Rs = Tr / Tr0, Ts / Ts0
        Rl = 0.62 * Rr + 0.38 * Rs; Rsat = 0.62 * Rr ** 0.7 + 0.38 * Rs ** 0.7
        F0 = eG / eH
        eta = eG * Rsat
        R5 = 1.2 * (1 + eta * Om0 * 5 * GYR) ** 0.5
        res[(g, f, k)] = (F0 * Rl, F0 * Rsat, R5)
        row.append(f"{F0*Rl:5.2f} {F0*Rsat:5.2f} {R5:4.2f}")
    P(" | ".join(row))
P("(halo of same density: R5 = 1.56-1.74 ; observed IFU mean 1.17, most 1-1.4)")
pickle.dump(res, open("e1145_family.pkl", "wb"))
open("out_e1145_family.txt", "w").write("\n".join(out) + "\n")
