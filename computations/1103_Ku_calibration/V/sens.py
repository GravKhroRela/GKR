"""Sensitivity of K_sp (Vinf) to M200 prior, Jacobi at present distance, dIrr edge at r200."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1103/V")
from win import *
S = {r["nom"]: r for r in rows(DATA + "dsph_847.csv")}
print("# name : Vinf(Ksp) base | M200 x0.3 | M200 x3 | R_J at present dGC | (dIrr) edge at r200")
for d in D16:
    s = f"{d['name']:9s}"
    for fM in (1, 0.3, 3):
        p = profile(d, "read", None, d["M200"] * fM)
        if p is None: s += "   fail"; continue
        R = jacobi_R(p, d["rp"]) if d["type"] == "dSph" else edge_R(p)
        s += f" {vinf(make_obj(p, R, 400).K_spont()):6.2f}"
    p = profile(d)
    if d["type"] == "dSph":
        dgc = float(S[{"UMi": "UrsaMinor"}.get(d["name"], d["name"])]["dGC"])
        s += f" | RJ(dGC={dgc:.0f}) {vinf(make_obj(p, jacobi_R(p, dgc), 400).K_spont()):6.2f}"
    else:
        s += f" | r200 {vinf(make_obj(p, r200(d['M200']), 400).K_spont()):6.2f}"
    print(s)
