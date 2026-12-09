"""Analysis T1/T2/T3 for verifier V (study 1092).  Reads results/*.json, writes analysis.json
and resultats_par_galaxie_V.json."""
import json, glob, os
import numpy as np
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
KAPPAS = [0.03, 0.1, 0.3, 1.0, 3.0]
NS = [0, 1, 2]
rng = np.random.default_rng(1092)

gals = [json.load(open(f)) for f in sorted(glob.glob(f"{HERE}/results/*.json"))]
names = [g["name"] for g in gals]
Ng = len(gals)
law = np.array([g["law"]["chi2"] for g in gals])
chi = {(n, k): np.array([g["models"][f"n{n}_k{k}"]["chi2"] for g in gals]) for n in NS for k in KAPPAS}
cls = np.array([g["cls"] for g in gals])
Mb = np.array([g["Mb"] for g in gals])
out = {"N_galaxies": Ng, "classes": {c: int((cls == c).sum()) for c in ("dwarf", "LSB", "HSB")}}

# ---------------- T1
T1 = {}
for n in NS:
    for k in KAPPAS:
        d = chi[(n, k)] - law
        boot = np.array([d[rng.integers(0, Ng, Ng)].sum() for _ in range(10000)])
        T1[f"n{n}_k{k}"] = dict(dchi2_total=float(d.sum()),
                                by_class={c: float(d[cls == c].sum()) for c in ("dwarf", "LSB", "HSB")},
                                n_better=int((d < 0).sum()), n_worse=int((d > 0).sum()),
                                boot_frac_worse=float((boot > 0).mean()),
                                boot_p16_p84=[float(np.percentile(boot, 16)), float(np.percentile(boot, 84))])
out["T1"] = T1
best_global = {}
for n in NS:
    kb = min(KAPPAS, key=lambda k: T1[f"n{n}_k{k}"]["dchi2_total"])
    best_global[n] = kb
out["best_global_kappa"] = {f"n{n}": best_global[n] for n in NS}
# comparison with n=0 at best global
ref0 = chi[(0, best_global[0])]
out["vs_n0"] = {}
for n in (1, 2):
    d = chi[(n, best_global[n])] - ref0
    boot = np.array([d[rng.integers(0, Ng, Ng)].sum() for _ in range(10000)])
    out["vs_n0"][f"n{n}"] = dict(dchi2_total=float(d.sum()), boot_frac_worse=float((boot > 0).mean()),
                                 by_class={c: float(d[cls == c].sum()) for c in ("dwarf", "LSB", "HSB")})


# ---------------- T2
def spear(x, y):
    if len(x) < 3:
        return dict(N=len(x), rho=None, p=None)
    r, p = spearmanr(x, y)
    return dict(N=int(len(x)), rho=float(r), p=float(p))


T2 = {}
per_gal_best = {}
for n in NS:
    allk = [0.0] + KAPPAS
    M = np.vstack([law] + [chi[(n, k)] for k in KAPPAS])  # (6, Ng)
    jb = M.argmin(axis=0)
    kbest = np.array([allk[j] for j in jb])
    cbest = M.min(axis=0)
    per_gal_best[n] = (kbest, cbest)
    gain_law = law - cbest
    cg = chi[(n, best_global[n])]
    gain_glob = cg - cbest
    res = {}
    sel = gain_law > 4
    x = np.log10(kbest[sel]); y = np.log10(Mb[sel])
    res["main_gain_law_gt4"] = dict(spear(x, y), pct_kbest={p: float(np.percentile(kbest[sel], p)) for p in (16, 50, 84)},
                                    n_top=int((kbest[sel] == 3.0).sum()),
                                    n_bottom=int((kbest[sel] == 0.03).sum()),
                                    counts={str(k): int((kbest[sel] == k).sum()) for k in KAPPAS})
    # by class within selection
    for c in ("dwarf", "LSB", "HSB"):
        s2 = sel & (cls == c)
        res["main_gain_law_gt4"][f"N_{c}"] = int(s2.sum())
    for thr in (4, 9):
        s = gain_glob > thr
        s_pos = s & (kbest > 0)
        r1 = spear(np.log10(kbest[s_pos]), np.log10(Mb[s_pos]))
        kk = np.where(kbest > 0, kbest, 0.01)
        r2 = spear(np.log10(kk[s]), np.log10(Mb[s]))
        res[f"control_gain_glob_gt{thr}"] = dict(N_selected=int(s.sum()), N_law_best=int((s & (kbest == 0)).sum()),
                                                excl_law=r1, law_as_0p01=r2,
                                                pct_kbest_excl_law={p: float(np.percentile(kbest[s_pos], p)) for p in (16, 50, 84)} if s_pos.sum() else None,
                                                n_top=int((kbest[s] == 3.0).sum()))
    res["all_galaxies"] = dict(n_top=int((kbest == 3.0).sum()), n_law_best=int((kbest == 0).sum()),
                               spearman_all_with_law_as_0p01=spear(np.log10(np.where(kbest > 0, kbest, 0.01)), np.log10(Mb)))
    T2[f"n{n}"] = res
out["T2"] = T2

# ---------------- criteria
rho0 = T2["n0"]["main_gain_law_gt4"]["rho"]
crit = {}
for n in (1, 2):
    r = T2[f"n{n}"]["main_gain_law_gt4"]
    loss = out["vs_n0"][f"n{n}"]["dchi2_total"]  # >0 means worse than n=0
    vanishes = (abs(r["rho"]) <= 0.2) or (r["p"] > 0.05)
    if vanishes and loss <= 0:
        verdict = "OUI"
    elif abs(r["rho"]) > 0.5 or loss > 50:
        verdict = "NON"
    elif (abs(r["rho"]) <= 0.5 * abs(rho0)) or (vanishes and loss < 50):
        verdict = "PARTIEL"
    else:
        verdict = "NON (corrélation ni disparue ni divisée par deux)"
    crit[f"n{n}"] = dict(rho=r["rho"], p=r["p"], rho_n0=rho0, loss_vs_n0=loss, verdict=verdict)
out["criteres"] = crit

# ---------------- T3
T3 = {}
for nm in ("DDO154", "DDO168", "IC2574", "NGC3109", "NGC2841", "NGC7331"):
    if nm not in names:
        continue
    g = gals[names.index(nm)]
    e = dict(cls=g["cls"], Mb=g["Mb"], law=dict(chi2=g["law"]["chi2"], Yd=g["law"]["Yd"], fD=g["law"]["fD"], inc=g["law"]["inc"]))
    for n in NS:
        kb, cb = per_gal_best[n]
        j = names.index(nm)
        e[f"n{n}"] = {str(k): round(g["models"][f"n{n}_k{k}"]["chi2"] - g["law"]["chi2"], 2) for k in KAPPAS}
        e[f"n{n}"]["kbest"] = float(kb[j])
        m = g["models"][f"n{n}_k{kb[j]}"] if kb[j] > 0 else g["law"]
        e[f"n{n}"]["best_params"] = dict(Yd=m["Yd"], fD=m["fD"], inc=m["inc"], chi2=m["chi2"], npts=g["npts"])
    T3[nm] = e
out["T3"] = T3
json.dump(out, open(f"{HERE}/analysis.json", "w"), indent=1)

# per-galaxy JSON
pg = []
for j, g in enumerate(gals):
    e = dict(name=g["name"], cls=g["cls"], Q=g["Q"], npts=g["npts"], Mb=g["Mb"], vlast3=g["vlast3"],
             SBdisk=g["SBdisk"], law=dict((k, g["law"][k]) for k in ("chi2", "chi2_data", "Yd", "fD", "inc")))
    for n in NS:
        e[f"n{n}"] = {str(k): dict((kk, g["models"][f"n{n}_k{k}"][kk]) for kk in ("chi2", "chi2_data", "Yd", "fD", "inc"))
                      for k in KAPPAS}
        e[f"n{n}"]["kappa_best"] = float(per_gal_best[n][0][j])
        e[f"n{n}"]["gain_vs_law"] = float(law[j] - per_gal_best[n][1][j])
    pg.append(e)
json.dump(pg, open(f"{HERE}/resultats_par_galaxie_V.json", "w"), indent=1)
print(json.dumps({k: out[k] for k in ("N_galaxies", "classes", "best_global_kappa", "vs_n0", "criteres")}, indent=1))
for k, v in T1.items():
    print(k, round(v["dchi2_total"], 1), {c: round(x, 1) for c, x in v["by_class"].items()}, v["n_better"], v["n_worse"], v["boot_frac_worse"])
for n in NS:
    print(f"n{n}", json.dumps(T2[f"n{n}"], indent=None))
