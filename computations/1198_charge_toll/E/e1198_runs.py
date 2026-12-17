"""Runs for 1198 / E (Q2 tables and Q2bis Eddington bound). Outputs are quoted in ANALYTIQUE.md."""
import sys
import numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1198/E")
import e1198 as E8  # noqa: E402

for m in [1e10, 3e10, 1e11, 3.2e11, 1e12, 3.2e12, 6e12]:
    T = E8.excess_table(m)
    H = T["H"]
    for lab, x in (("0.1R500", 0.1 * H["r500"]), ("R500", H["r500"])):
        i = np.argmin(abs(T["r"] - x))
        print(m, lab, T["h"][i] / T["p"][i], np.sqrt(T["dmu"][i]), T["dil"][i], T["need"][i], T["drho"][i] / T["rho"][i])
for m in [1e11, 1e12, 3.2e12]:
    H = E8.H7.halo(m)
    for Rw in (H["r500"], H["r200"], 2.4 * H["r200"]):
        print(m, Rw, E8.affected_fraction(H, Rw, [0.1 * H["r500"], H["r500"]]))
