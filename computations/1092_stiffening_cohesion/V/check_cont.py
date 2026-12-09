"""Addendum A checks: (1) extra-start fits of 10 random galaxies vs merged result (pass 1 + pass 2);
(2) paired bootstrap of rho(n=2)/rho(n=0) under the main rule. Writes optcheck_cont.json."""
import json, glob, os
import numpy as np
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__))
G = {g["name"]: g for g in json.load(open(f"{HERE}/resultats_par_galaxie_V_addendumA.json"))}
out = dict(extra=[])
for f in sorted(glob.glob(f"{HERE}/results_cont_extra/*.json")):
    e = json.load(open(f))
    for n in ("n2", "n0"):
        m = G[e["name"]][n]
        out["extra"].append(dict(gal=e["name"], n=n, chi2_merged=m["chi2"], chi2_extra=e[n]["chi2"],
                                 diff=e[n]["chi2"] - m["chi2"], lk_merged=m["log10_kappa0"], lk_extra=e[n]["log10_kappa0"]))
d = np.array([o["diff"] for o in out["extra"]])
out["extra_summary"] = dict(n_cases=int(d.size), n_extra_better_by_0p1=int((d < -0.1).sum()), min_diff=float(d.min()))
names = list(G); N = len(names)
Mb = np.log10([G[x]["Mb"] for x in names])
lk = {n: np.array([G[x][n]["log10_kappa0"] for x in names]) for n in ("n2", "n0")}
sel = {n: np.array([G[x][n]["selected_gain_gt4"] for x in names]) for n in ("n2", "n0")}
rng = np.random.default_rng(7); rat = []
for _ in range(4000):
    j = rng.integers(0, N, N)
    r = {n: spearmanr(lk[n][j][sel[n][j]], Mb[j][sel[n][j]])[0] for n in ("n2", "n0")}
    rat.append(r["n2"] / r["n0"])
rat = np.array(rat)
out["ratio_bootstrap"] = dict(median=float(np.median(rat)), p16_p84=[float(np.percentile(rat, 16)), float(np.percentile(rat, 84))],
                              P_ratio_le_0p5=float((rat <= 0.5).mean()))
# upper-bound galaxies (selected)
out["upper_bound_selected"] = {n: [dict(name=x, cls=G[x]["cls"], Mb=G[x]["Mb"], gain=G[x][n]["gain_vs_law"], Yd=G[x][n]["Yd"],
                                        fD=G[x][n]["fD"], grid_best_kappa=G[x][n]["grid_best_kappa"])
                                   for x in names if G[x][n]["selected_gain_gt4"] and G[x][n]["at_upper"]] for n in ("n2", "n0")}
json.dump(out, open(f"{HERE}/optcheck_cont.json", "w"), indent=1)
print(json.dumps(out["extra_summary"]), json.dumps(out["ratio_bootstrap"]))
for n in ("n2", "n0"):
    print(n, [(u["name"], u["cls"], "%.1e" % u["Mb"], round(u["fD"], 2), round(u["Yd"], 2)) for u in out["upper_bound_selected"][n]])
