"""Usage: mc_sigma.py [variant] [strict]. Robustness of the dwarf sorting to sigma errors (K_spont scaled as sigma^2; K_plateau/K_spont kept)."""
import sys, csv; sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
import numpy as np
def rd(p): return [r for r in csv.DictReader(l for l in open(p) if not l.startswith("#") and l.strip())]
sats = {r["nom"]: (float(r["sig"]), 0.5*(float(r["sig_em"])+float(r["sig_ep"]))) for r in rd("/home/claude/depot_gkr/data/astro/dsph_847.csv")}
iso = {r["nom"]: (float(r["sig"]), 0.5*(float(r["em"])+float(r["ep"]))) for r in rd("/home/claude/depot_gkr/data/astro/isolated_855.csv")}
variant = sys.argv[1] if len(sys.argv) > 1 else "base"; strict = len(sys.argv) > 2
base = {}
for l in open(f"/home/claude/gkr/dossier_1102/V/out_q2_{variant}.txt"):
    if l.startswith("#"): continue
    p = l.split(); base[p[1]] = (p[0], float(p[8]), float(p[10]) if strict else float(p[8]))
rng = np.random.default_rng(1102)
grid = np.linspace(5, 20, 1501)
def score(vs, vp, kind):
    sat_ok = np.ones_like(grid, bool); n_iso = np.zeros_like(grid)
    for nm in vs:
        if kind[nm] == "sat":
            if nm not in ("Fornax", "LeoI"): sat_ok &= grid > vs[nm]
        elif kind[nm] == "iso_N": n_iso += grid > vs[nm]
        else: n_iso += grid < vp[nm]
    return sat_ok, n_iso
kind = {k: v[0] for k, v in base.items()}
vs0 = {k: v[1] for k, v in base.items()}; vp0 = {k: v[2] for k, v in base.items()}
ok, n = score(vs0, vp0, kind)
print(f"variant={variant} strict={strict}")
best = n[ok].max(); w = grid[ok & (n >= 10)]
print(f"nominal: best isolated {best:.0f}/13; window >=10/13: V_inf in [{w.min():.2f},{w.max():.2f}]" if len(w) else f"nominal: best isolated {best:.0f}/13; no window >=10/13")
wb = grid[ok & (n >= best)]; print(f"nominal window {best:.0f}/13: [{wb.min():.2f},{wb.max():.2f}]")
res = []
for t in range(4000):
    vs, vp = {}, {}
    for k in base:
        s, e = sats[k] if k in sats else iso[k]
        f = max(s + e * rng.standard_normal(), 0.3 * s) / s
        vs[k] = vs0[k] * f; vp[k] = vp0[k] * f
    ok, n = score(vs, vp, kind)
    res.append(n[ok].max() if ok.any() else 0)
res = np.array(res)
print("MC over sigma errors: P(best >= 10/13) = %.2f ; P(>=12) = %.2f ; median best = %.0f" % (np.mean(res >= 10), np.mean(res >= 12), np.median(res)))
