"""Supercriticality check with relaxed penalty: min F/scale over several starts at K = f * Ksp."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1103/V")
from win import *
for d in D16:
    if d["name"] not in ("Draco", "Sculptor", "Fornax", "WLM", "Aquarius", "DDO154"): continue
    p = profile(d)
    R = jacobi_R(p, d["rp"]) if d["type"] == "dSph" else edge_R(p)
    o = make_obj(p, R, 300); Ks = o.K_spont()
    print(d["name"], " ".join(f"f={f}:{o.Fmin_multi(f*Ks):.2e}" for f in (0.98, 1.02, 1.1, 1.3)), flush=True)
