"""Optimiser check for Addendum B: on 12 galaxies (10 random + NGC5907, NGC4013 known bimodal cases),
dense profile in log10 kappa0 (0.125 dex steps, y re-minimised at each node) and extra 2D Nelder-Mead
starts from the 2 best dense nodes; compare with results_fixD. Writes checks_fixD.json."""
import json, os
import numpy as np
from scipy.optimize import minimize
import fit_fixD as F

HERE = F.HERE
tab, names = F.sample()
rng = np.random.default_rng(10923)
pick = sorted(set(list(rng.choice(names, 10, replace=False)) + ["NGC5907", "NGC4013"]))
out = []
for nm in pick:
    ref = json.load(open(f"{HERE}/results_fixD/{nm}.json"))
    g = F.GalaxyFixD(nm, tab[nm])
    for n in F.NS:
        g.xcache = {}
        lks = np.linspace(F.LK_LO, F.LK_HI, 37)
        prof = [(lk,) + g.prof_y(lk, n) for lk in lks]
        prof.sort(key=lambda t: t[2])
        best = prof[0][2]
        for lk, y, c in prof[:2]:
            s = np.array([y, lk])
            r = minimize(lambda p: g.obj(p[0], p[1], n), s, method="Nelder-Mead",
                         options={"xatol": 2e-4, "fatol": 2e-4, "maxfev": 500,
                                  "initial_simplex": np.array([s, s + [0.04, 0], s + [0, -0.15]])})
            best = min(best, r.fun)
        d = dict(name=nm, n=n, chi2_main=ref[f"n{n}"]["chi2"], chi2_check=float(best),
                 improvement=float(ref[f"n{n}"]["chi2"] - best), lk_main=ref[f"n{n}"]["log10_kappa0"],
                 lk_dense_best_node=float(prof[0][0]))
        out.append(d)
        print(d, flush=True)
json.dump(out, open(f"{HERE}/checks_fixD.json", "w"), indent=1)
print("max improvement", max(d["improvement"] for d in out))
