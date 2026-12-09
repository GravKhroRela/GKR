"""Numerical checks: (a) uniqueness of the minimiser from several starting guesses,
(b) convergence of chi2 with grid resolution at the best-fit parameters."""
import json, os, sys
import numpy as np
import fit
from fit import Galaxy, sample
from gkrsolver import Problem, law_x, A0, make_grid

HERE = os.path.dirname(os.path.abspath(__file__))
tab, names = sample()
test = ["DDO154", "DDO168", "IC2574", "NGC3109", "NGC2841", "NGC7331", "UGC02953", "NGC2403", "UGC00128", "F568-3"]
test = [t for t in test if t in names]
rng = np.random.default_rng(7)
out = {"uniqueness": [], "resolution": []}
for nm in test:
    res = json.load(open(f"{HERE}/results/{nm}.json"))
    for n in (0, 1, 2):
        for k0 in (0.03, 0.3, 3.0):
            m = res["models"][f"n{n}_k{k0}"]
            # ---- uniqueness
            g = Galaxy(nm, tab[nm])
            Yd = 0.5 * 10 ** m["y"]
            gbg = (g.Ggas + Yd * g.Gstar) / A0
            P = Problem(g.rg * m["fD"], gbg, k0, n)
            xl = law_x(np.maximum(gbg, 0))
            starts = {"law": xl, "half_law": 0.5 * xl, "tiny": np.full_like(xl, 1e-4),
                      "near_sat": np.full_like(xl, 0.95), "random": rng.uniform(0, 0.9, xl.size)}
            sols = {}
            for s, x0 in starts.items():
                x, E, it, gn = P.solve(x0=x0.copy(), maxit=2000)
                sols[s] = (x, E, it, gn)
            Eref = sols["law"][1]
            xref = sols["law"][0]
            out["uniqueness"].append(dict(gal=nm, n=n, k0=k0, E_law_start=Eref,
                                          dE={s: float(v[1] - Eref) for s, v in sols.items()},
                                          max_dx={s: float(np.abs(v[0] - xref).max()) for s, v in sols.items()},
                                          iters={s: int(v[2]) for s, v in sols.items()}))
            # ---- resolution
            row = dict(gal=nm, n=n, k0=k0, chi2={})
            for (ng, nu) in ((500, 500), (1000, 1000), (2000, 2000), (8000, 8000)):
                fit.NG, fit.NU = ng, nu
                g2 = Galaxy(nm, tab[nm])
                vm, _ = g2.vmod(m["y"], m["fD"], k0, n)
                row["chi2"][f"{ng}+{nu}"] = float(g2.chi2_given_v(vm, m["y"], m["fD"]))
            fit.NG, fit.NU = 2000, 2000
            out["resolution"].append(row)
            print(nm, n, k0, "maxdx", max(out["uniqueness"][-1]["max_dx"].values()),
                  "dE", max(abs(v) for v in out["uniqueness"][-1]["dE"].values()),
                  {k: round(v - row["chi2"]["2000+2000"], 4) for k, v in row["chi2"].items()}, flush=True)
json.dump(out, open(f"{HERE}/checks.json", "w"), indent=1)
