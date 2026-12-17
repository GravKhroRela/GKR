"""V 1196 -- window, misclassification factors (C3), generic ellipticals, combined ranking.

Run after v1196_sparc.py and v1196_groups.py:  python3 -I v1196_window.py
"""
import os
import sys
import csv
import json
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v1196_common import (G, nl3, m_crit, ZETA32, nfw_from_Delta, nfw_rDelta, nfw_rho,
                          nfw_mass, c200_DM14)

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
M0 = 2.0


def rd(name):
    return list(csv.DictReader(open(os.path.join(OUT, name))))


sp, ga, mi, xc, dw = (rd("sparc_nl3.csv"), rd("groups_gastaldello.csv"), rd("groups_milgrom.csv"),
                      rd("clusters_xcop.csv"), rd("dwarfs.csv"))
f = lambda x: float(x) if x not in ("", "nan") else np.nan

# ------------------------------------------------ polarised set: lower envelope -> m_max
pol = {}
for col in ["nl3_min", "nl3_last", "nl3_min_w7", "nl3_min_w0", "nl3_min_S2", "nl3_last_S2",
            "nl3_min_mean3", "nl3_min_nfwcap"]:
    v = np.array([f(r[col]) for r in sp])
    k = int(np.nanargmin(v))
    pol[col] = (sp[k]["name"], float(m_crit(v[k], M0)))
# ------------------------------------------------ non-polarised set: upper envelope -> m_min
npg = [r for r in ga if f(r["M500"]) > 1.7e13]
non = {}
for col in ["nl3_rD", "nl3_r2500", "nl3_r500", "nl3_0.1r500", "nl3_rD_sigVc"]:
    v = np.array([f(r[col]) for r in npg]); k = int(np.argmax(v))
    non["gast_" + col] = (npg[k]["name"], float(m_crit(v[k], M0)))
mie = [r for r in mi if r["excess"] == "True"]
for col in ["nl3_mean", "nl3_mean_sigVc", "nl3_sis"]:
    v = np.array([f(r[col]) for r in mie]); k = int(np.argmax(v))
    non["milg_" + col] = (mie[k]["name"], float(m_crit(v[k], M0)))
for col in ["nl3_0.1R500", "nl3_R500", "nl3_R200"]:
    v = np.array([f(r[col]) for r in xc]); k = int(np.argmax(v))
    non["xcop_" + col] = (xc[k]["name"], float(m_crit(v[k], M0)))

# ------------------------------------------------ C3: misclassified systems at given m
def miscl(m):
    s = (M0 / m) ** 4
    out = []
    for r in sp:
        for col in ["nl3_min", "nl3_min_S2"]:
            q = f(r[col]) * s
            if q < ZETA32:
                out.append(("SPARC " + col, r["name"], q, ZETA32 / q))
    for r in npg:
        q = f(r["nl3_rD"]) * s
        if q > ZETA32:
            out.append(("groupe X r_D", r["name"], q, q / ZETA32))
    for r in mie:
        for col in ["nl3_mean", "nl3_sis"]:
            q = f(r[col]) * s
            if q > ZETA32:
                out.append(("Milgrom " + col, r["name"], q, q / ZETA32))
    for r in xc:
        for col in ["nl3_R500", "nl3_R200", "nl3_0.1R500"]:
            q = f(r[col]) * s
            if q > ZETA32:
                out.append(("X-COP " + col, r["name"], q, q / ZETA32))
    return out

mis = {m: miscl(m) for m in [2.0, 2.5, 3.0, 3.5, 4.0, 4.6, 5.0]}

# ------------------------------------------------ generic ellipticals / groups by M500 only
def generic_M500(M500, m):
    # find M200 giving this M500 with DM14 concentration
    from scipy.optimize import brentq
    def g(lM200):
        M200 = 10**lM200; c = c200_DM14(M200)
        rs, rhos, r200 = nfw_from_Delta(M200, 200, c)
        return np.log10(nfw_mass(nfw_rDelta(rs, rhos, 500), rs, rhos) / M500)
    M200 = 10 ** brentq(g, 10, 17)
    c = c200_DM14(M200)
    rs, rhos, r200 = nfw_from_Delta(M200, 200, c)
    res = {}
    for tag, D in [("r2500", 2500), ("r500", 500)]:
        r = nfw_rDelta(rs, rhos, D)
        rho = nfw_rho(r, rs, rhos) * (1 - 0.157)
        sig = np.sqrt(G * nfw_mass(r, rs, rhos) / r / 2)
        res[tag] = float(nl3(rho, sig, m))
    r5 = nfw_rDelta(rs, rhos, 500)
    for frac in [0.05, 0.1]:
        r = frac * r5
        rho = nfw_rho(r, rs, rhos) * (1 - 0.157)
        sig = np.sqrt(G * nfw_mass(r, rs, rhos) / r / 2)
        res[f"{frac}r500"] = float(nl3(rho, sig, m))
    res["r500_kpc"] = float(r5)
    return res

ell = {f"{M:.0e}": {m: generic_M500(M, m) for m in [2.0, 3.0, 3.46, 4.0, 5.41]} for M in [2e12, 5e12, 1.7e13]}

summ = dict(m_max=pol, m_min=non,
            miscl={str(m): [(a, b, round(c, 3), round(d, 2)) for a, b, c, d in v] for m, v in mis.items()},
            generic=ell)
json.dump(summ, open(os.path.join(OUT, "window_summary.json"), "w"), indent=1)
print("m_max (polarised galaxies):")
for k, v in pol.items(): print("  ", k, v)
print("m_min (non-polarised):")
for k, v in non.items(): print("  ", k, v)
for m, v in mis.items():
    cats = {}
    for a, b, c, d in v: cats.setdefault(a, []).append((b, round(d, 2)))
    print(f"m={m}:", {k: (len(x), sorted(x, key=lambda t: -t[1])[:4]) for k, x in cats.items()})
print("generic ellipticals/groups (n lambda^3):")
for M, d in ell.items():
    for m, r in d.items(): print("  ", M, m, {k: round(x, 3) for k, x in r.items()})

# ------------------------------------------------ combined ranking at 2 eV
rank = []
for r in sp:
    rank.append(("SPARC (min brut)", r["name"], f(r["nl3_min"]), "P"))
    rank.append(("SPARC (min, S>=2)", r["name"], f(r["nl3_min_S2"]), "P"))
for r in ga:
    rank.append(("Groupe X r_D", r["name"], f(r["nl3_rD"]), "NP" if f(r["M500"]) > 1.7e13 else "?"))
for r in mi:
    rank.append(("Groupe Milgrom (SIS)", r["name"], f(r["nl3_sis"]), "NP" if r["excess"] == "True" else "?"))
for r in xc:
    for col in ["nl3_0.1R500", "nl3_R500", "nl3_R200"]:
        rank.append(("X-COP " + col[4:], r["name"], f(r[col]), "NP"))
for r in dw:
    rank.append(("Naine " + r["kind"], r["name"], f(r["nl3"]), "sat" if r["kind"] == "satellite" else "iso"))
rank = [t for t in rank if np.isfinite(t[2])]
rank.sort(key=lambda t: t[2])
with open(os.path.join(OUT, "ranking_2eV.csv"), "w") as fo:
    fo.write("rank,categorie,nom,nl3_2eV,m_crit_eV,classe_cible\n")
    for i, (a, b, c, d) in enumerate(rank):
        fo.write(f"{i+1},{a},{b},{c:.4g},{m_crit(c, M0):.3f},{d}\n")
