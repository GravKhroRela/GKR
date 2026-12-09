"""Addendum B analysis (verifier V): fixed distance (f_D = 1).
Selection: chi2_law(fixed D) - chi2_best(fixed D) > 4. Spearman log10 kappa0 vs log10 Mb.
Part (a): galaxies at the upper bound in the addendum-A n = 2 run: kappa0 and
chi2(kappa0=30) - chi2(kappa0=0.1) with D free (addendum A: best continuous fit at the bound vs grid
point kappa0 = 0.1 with D, Yd, i free) and with D fixed (Yd, i re-optimised at each kappa0).
Writes analysis_addendumB.json and resultats_par_galaxie_V_addendumB.json."""
import json, glob, os
import numpy as np
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
NS = [2, 0]
rng = np.random.default_rng(10922)
NBOOT = 4000

G = [json.load(open(f)) for f in sorted(glob.glob(f"{HERE}/results_fixD/*.json"))]
A = {g["name"]: g for g in json.load(open(f"{HERE}/resultats_par_galaxie_V_addendumA.json"))}
names = np.array([g["name"] for g in G])
cls = np.array([g["cls"] for g in G])
Mb = np.array([g["Mb"] for g in G])
law = np.array([g["law"]["chi2"] for g in G])
out = dict(N_galaxies=len(G), sum_chi2_law_fixD=float(law.sum()),
           sum_chi2_law_Dfree=float(sum(g["chi2_law_Dfree"] for g in G)))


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
    lk = np.array([g[f"n{n}"]["log10_kappa0"] for g in G])
    lo = np.array([g[f"n{n}"]["at_lower"] for g in G])
    hi = np.array([g[f"n{n}"]["at_upper"] for g in G])
    # optimiser check: best NM result never worse than best profile node
    pmin = np.array([min(p["chi2"] for p in g[f"n{n}"]["profile"]) for g in G])
    # bimodality: separate local minimum on the profile (interior or edge) within 10 of the best?
    gain = law - chi
    res = dict(sum_dchi2_vs_law=float((chi - law).sum()),
               max_chi2_minus_profile_min=float((chi - pmin).max()),
               mean_gain_over_profile=float((pmin - chi).mean()),
               all_galaxies=summary(lk, lo, hi, np.ones(len(G), bool)))
    for thr in (4, 2, 9):
        sel = gain > thr
        s = summary(lk, lo, hi, sel)
        for c in ("dwarf", "LSB", "HSB"):
            s[c] = summary(lk, lo, hi, sel & (cls == c))
        s["excluding_bound_galaxies"] = summary(lk, lo, hi, sel & ~lo & ~hi)
        res[f"gain_law_gt{thr}"] = s
    sel = gain > 4
    res["upper_bound_selected"] = [str(x) for x in names[sel & hi]]
    res["lower_bound_selected"] = [str(x) for x in names[sel & lo]]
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
                                 P_absrho_gt_0p3=float((np.abs(rhos) > 0.3).mean()),
                                 P_p_gt_0p05=float((ps > 0.05).mean()))
    out[f"n{n}"] = res

# paired bootstrap of rho(n2) and rho(n0), main rule
lk2 = np.array([g["n2"]["log10_kappa0"] for g in G]); lk0 = np.array([g["n0"]["log10_kappa0"] for g in G])
s2 = law - np.array([g["n2"]["chi2"] for g in G]) > 4
s0 = law - np.array([g["n0"]["chi2"] for g in G]) > 4
cnt = dict(oui=0, partiel=0, indecis=0)
for _ in range(NBOOT):
    j = rng.integers(0, len(G), len(G))
    r2, p2 = spearmanr(lk2[j][s2[j]], np.log10(Mb[j][s2[j]]))
    r0, p0 = spearmanr(lk0[j][s0[j]], np.log10(Mb[j][s0[j]]))
    if (abs(r2) <= 0.2 or p2 > 0.05) and abs(r0) > 0.4:
        cnt["oui"] += 1
    elif abs(r2) > 0.3:
        cnt["partiel"] += 1
    else:
        cnt["indecis"] += 1
out["bootstrap_reading_fractions"] = {k: v / NBOOT for k, v in cnt.items()}

# reading fixed in Addendum B
r2 = out["n2"]["gain_law_gt4"]; r0 = out["n0"]["gain_law_gt4"]
if (abs(r2["rho"]) <= 0.2 or r2["p"] > 0.05) and abs(r0["rho"]) > 0.4:
    v = "OUI conditionnel (tendance résiduelle de n=2 due au compromis avec la distance)"
elif abs(r2["rho"]) > 0.3:
    v = "PARTIEL maintenu (tendance dans les données)"
else:
    v = "indécis"
out["lecture_addendumB"] = dict(n2_rho=r2["rho"], n2_p=r2["p"], n0_rho=r0["rho"], n0_p=r0["p"], verdict=v)

# part (a)
Gd = {g["name"]: g for g in G}
grid = {g: json.load(open(f"{HERE}/results/{g}.json")) for g in A if A[g]["n2"]["at_upper"]}
pa = []
for nm in sorted(grid):
    a = A[nm]["n2"]
    gr = grid[nm]["models"]
    b = Gd[nm]["n2"]
    pa.append(dict(name=nm, cls=A[nm]["cls"], Mb=A[nm]["Mb"], selected_addendumA=a["selected_gain_gt4"],
                   Dfree=dict(kappa0=a["kappa0"], fD=a["fD"], Yd=a["Yd"],
                              dchi2_k30_minus_k0p1=a["chi2"] - gr["n2_k0.1"]["chi2"],
                              gain_vs_law=a["gain_vs_law"]),
                   Dfixed=dict(kappa0=b["kappa0"], Yd=b["Yd"], inc=b["inc"],
                               dchi2_k30_minus_k0p1=b["chi2_k30"] - b["chi2_k0p1"],
                               gain_vs_law=Gd[nm]["law"]["chi2"] - b["chi2"],
                               selected=bool(Gd[nm]["law"]["chi2"] - b["chi2"] > 4))))
out["partie_a_borne_haute_addA_n2"] = pa
json.dump(out, open(f"{HERE}/analysis_addendumB.json", "w"), indent=1)

pg = []
for g in G:
    e = dict(name=g["name"], cls=g["cls"], Mb=g["Mb"], npts=g["npts"], D=g["D"], eD=g["eD"],
             chi2_law_fixD=g["law"]["chi2"], Yd_law_fixD=g["law"]["Yd"], inc_law_fixD=g["law"]["inc"],
             chi2_law_Dfree=g["chi2_law_Dfree"])
    for n in NS:
        m = g[f"n{n}"]
        e[f"n{n}"] = {k: m[k] for k in ("chi2", "chi2_data", "Yd", "inc", "kappa0", "log10_kappa0",
                                        "at_lower", "at_upper", "chi2_k30", "chi2_k0p1")}
        e[f"n{n}"]["profile"] = [[p["lk"], p["chi2"]] for p in m["profile"]]
        e[f"n{n}"]["gain_vs_law"] = g["law"]["chi2"] - m["chi2"]
        e[f"n{n}"]["selected_gain_gt4"] = bool(e[f"n{n}"]["gain_vs_law"] > 4)
        e[f"n{n}"]["addendumA_Dfree"] = {k: A[g["name"]][f"n{n}"][k] for k in ("kappa0", "fD", "Yd", "chi2",
                                                                              "selected_gain_gt4")}
    pg.append(e)
json.dump(pg, open(f"{HERE}/resultats_par_galaxie_V_addendumB.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "partie_a_borne_haute_addA_n2"}, indent=1))
for p in pa:
    print(p["name"], p["cls"], f"{p['Mb']:.3g}", p["selected_addendumA"],
          "Dfree k=%.3g fD=%.2f d=%+.1f" % (p["Dfree"]["kappa0"], p["Dfree"]["fD"], p["Dfree"]["dchi2_k30_minus_k0p1"]),
          "| Dfix k=%.3g Yd=%.2f d=%+.1f gain=%.1f sel=%s" % (p["Dfixed"]["kappa0"], p["Dfixed"]["Yd"],
                                                         p["Dfixed"]["dchi2_k30_minus_k0p1"],
                                                         p["Dfixed"]["gain_vs_law"], p["Dfixed"]["selected"]))
