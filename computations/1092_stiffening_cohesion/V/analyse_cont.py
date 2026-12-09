"""Addendum A analysis (verifier V): Spearman between fitted log10 kappa0 and log10 Mb,
selection = continuous best fit beats the law (grid value) by dchi2 > 4.
Writes analysis_addendumA.json and resultats_par_galaxie_V_addendumA.json."""
import json, glob, os
import numpy as np
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
NS = [2, 0]
rng = np.random.default_rng(10921)
NBOOT = 4000

# merge pass 1 (starts at the two best grid points) and pass 2 (wide starts): keep the lower chi2
G = []
for f in sorted(glob.glob(f"{HERE}/results_cont/*.json")):
    g = json.load(open(f))
    fw = f.replace("results_cont/", "results_cont_wide/")
    gw = json.load(open(fw))
    for n in NS:
        g[f"n{n}"]["pass"] = 1
        if gw[f"n{n}"]["chi2"] < g[f"n{n}"]["chi2"] - 1e-6:
            gw[f"n{n}"]["pass"] = 2
            gw[f"n{n}"]["improvement_over_pass1"] = g[f"n{n}"]["chi2"] - gw[f"n{n}"]["chi2"]
            g[f"n{n}"] = gw[f"n{n}"]
    G.append(g)
names = np.array([g["name"] for g in G])
cls = np.array([g["cls"] for g in G])
Mb = np.array([g["Mb"] for g in G])
law = np.array([g["chi2_law"] for g in G])
out = dict(N_galaxies=len(G))


def spear(x, y):
    if len(x) < 3:
        return dict(N=int(len(x)), rho=None, p=None)
    r, p = spearmanr(x, y)
    return dict(N=int(len(x)), rho=float(r), p=float(p))


def summary(lk, at_lo, at_hi, sel):
    d = spear(lk[sel], np.log10(Mb[sel]))
    k = 10 ** lk[sel]
    d.update(n_at_lower=int(at_lo[sel].sum()), n_at_upper=int(at_hi[sel].sum()),
             kappa0_p16_p50_p84=[float(np.percentile(k, p)) for p in (16, 50, 84)] if sel.sum() else None)
    return d


for n in NS:
    chi = np.array([g[f"n{n}"]["chi2"] for g in G])
    grid = np.array([g[f"n{n}"]["grid_best_chi2"] for g in G])
    lk = np.array([g[f"n{n}"]["log10_kappa0"] for g in G])
    lo = np.array([g[f"n{n}"]["at_lower"] for g in G])
    hi = np.array([g[f"n{n}"]["at_upper"] for g in G])
    gain = law - chi
    imp = np.array([g[f"n{n}"].get("improvement_over_pass1", 0.0) for g in G])
    res = dict(pass2_n_improved_gt0p1=int((imp > 0.1).sum()), pass2_improvements_gt0p1=sorted(
        [[str(nm), float(v)] for nm, v in zip(names, imp) if v > 0.1], key=lambda a: -a[1]),
               sum_dchi2_vs_law=float((chi - law).sum()),
               sum_dchi2_vs_grid_best=float((chi - grid).sum()),
               n_worse_than_grid_best_by_0p1=int((chi > grid + 0.1).sum()),
               max_worse_than_grid_best=float((chi - grid).max()),
               all_galaxies=summary(lk, lo, hi, np.ones(len(G), bool)))
    for thr in (4, 2, 9):
        sel = gain > thr
        s = summary(lk, lo, hi, sel)
        for c in ("dwarf", "LSB", "HSB"):
            s[c] = summary(lk, lo, hi, sel & (cls == c))
        s["excluding_bound_galaxies"] = summary(lk, lo, hi, sel & ~lo & ~hi)
        res[f"gain_law_gt{thr}"] = s
    # bootstrap over galaxies, main rule
    sel = gain > 4
    rhos, ps = [], []
    for _ in range(NBOOT):
        j = rng.integers(0, len(G), len(G))
        s = sel[j]
        if s.sum() < 5:
            continue
        r, p = spearmanr(lk[j][s], np.log10(Mb[j][s]))
        rhos.append(r); ps.append(p)
    rhos, ps = np.array(rhos), np.array(ps)
    res["bootstrap_main"] = dict(n=int(rhos.size), rho_median=float(np.median(rhos)),
                                 rho_p16_p84=[float(np.percentile(rhos, 16)), float(np.percentile(rhos, 84))],
                                 P_absrho_le_0p2=float((np.abs(rhos) <= 0.2).mean()),
                                 P_p_gt_0p05=float((ps > 0.05).mean()))
    out[f"n{n}"] = res

# criterion (global no-loss already established on the grid: n2 vs n0 = -270)
r2 = out["n2"]["gain_law_gt4"]
r0 = out["n0"]["gain_law_gt4"]
vanish = abs(r2["rho"]) <= 0.2 or r2["p"] > 0.05
control_ok = (r0["p"] < 0.05) and abs(r0["rho"]) > 0.3
if vanish:
    v = "OUI"
elif abs(r2["rho"]) > 0.5:
    v = "NON"
elif abs(r2["rho"]) <= 0.5 * abs(r0["rho"]):
    v = "PARTIEL"
else:
    v = "NON (corrélation ni disparue ni divisée par deux)"
out["critere"] = dict(n2_rho=r2["rho"], n2_p=r2["p"], n0_rho=r0["rho"], n0_p=r0["p"],
                      control_has_power=bool(control_ok), verdict=v if control_ok else v + " (témoin sans puissance : test non concluant)")
json.dump(out, open(f"{HERE}/analysis_addendumA.json", "w"), indent=1)

pg = []
for g in G:
    e = dict(name=g["name"], cls=g["cls"], Mb=g["Mb"], npts=g["npts"], chi2_law_grid=g["chi2_law"])
    for n in NS:
        m = g[f"n{n}"]
        e[f"n{n}"] = dict((k, m[k]) for k in ("chi2", "chi2_data", "Yd", "fD", "inc", "kappa0", "log10_kappa0",
                                              "at_lower", "at_upper", "grid_best_kappa", "grid_best_chi2", "pass"))
        e[f"n{n}"]["gain_vs_law"] = g["chi2_law"] - m["chi2"]
        e[f"n{n}"]["selected_gain_gt4"] = bool(g["chi2_law"] - m["chi2"] > 4)
    pg.append(e)
json.dump(pg, open(f"{HERE}/resultats_par_galaxie_V_addendumA.json", "w"), indent=1)
print(json.dumps(out, indent=1))
