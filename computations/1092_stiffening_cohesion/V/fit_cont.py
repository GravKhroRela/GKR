"""Addendum A (study 1092), verifier V: continuous free log10(kappa0) per galaxy.
Model: kappa(q) = kappa0 * U1''(q)^n, n in {0, 2}; D, i, Yd free with the same priors as fit.py.
log10 kappa0 is free in [-3, log10 30] (kappa0 in kpc^2); the objective is evaluated at the clipped
value, so the optimiser can reach the bound exactly.
Starts: the two best grid points of the same n (from results/<gal>.json).
Usage: python3 fit_cont.py WORKER NWORKERS [MODE]   (MODE 1 = extra-start check, 2 = wide pass)
Writes results_cont/<galaxy>.json (skips galaxies already done).
With EXTRA=1, writes results_cont_extra/ using extra starts (optimiser check)."""
import sys, os, json, time
import numpy as np
from scipy.optimize import minimize
from gkrsolver import A0, Problem
from fit import Galaxy, sample, KAPPAS

HERE = os.path.dirname(os.path.abspath(__file__))
LK_LO, LK_HI = -3.0, np.log10(30.0)
NS = [2, 0]


class GalaxyCont(Galaxy):
    def vmod_c(self, y, fD, k0, n):
        Yd = 0.5 * 10 ** y
        gbg = self.Ggas + Yd * self.Gstar
        P = Problem(self.rg * fD, gbg / A0, k0, n)
        x0 = self.xcache.get(n)
        x, E, it, gn = P.solve(x0=x0)
        self.xcache[n] = x
        q = A0 * x[self.idx]
        gb = gbg[self.idx]
        return np.sqrt(np.maximum((gb + q) * self.r * fD, 0.0)), (E, it, gn)

    def objective_c(self, p, n):
        y, fD, lk = p
        if not (0.2 < fD < 5.0) or abs(y) > 1.5:
            return 1e12
        lk = float(np.clip(lk, LK_LO, LK_HI))
        vm, _ = self.vmod_c(y, fD, 10 ** lk, n)
        return self.chi2_given_v(vm, y, fD)

    def fit_c(self, n, starts, maxfev=700):
        best, runs = None, []
        for s in starts:
            s = np.array(s, float)
            simplex = np.array([s, s + [0.05, 0, 0], s + [0, 0.3 * self.sD + 0.01, 0], s + [0, 0, 0.2]])
            res = minimize(self.objective_c, s, args=(n,), method="Nelder-Mead",
                           options={"xatol": 2e-4, "fatol": 2e-4, "initial_simplex": simplex, "maxfev": maxfev})
            # one restart from the optimum (NM can stall in 3D)
            s2 = res.x.copy()
            simplex = np.array([s2, s2 + [0.03, 0, 0], s2 + [0, 0.2 * self.sD + 0.01, 0], s2 + [0, 0, 0.1]])
            res2 = minimize(self.objective_c, s2, args=(n,), method="Nelder-Mead",
                            options={"xatol": 2e-4, "fatol": 2e-4, "initial_simplex": simplex, "maxfev": maxfev})
            if res2.fun < res.fun:
                res2.nfev += res.nfev
                res = res2
            runs.append(dict(start=[float(v) for v in s], chi2=float(res.fun), nfev=int(res.nfev)))
            if best is None or res.fun < best.fun:
                best = res
        y, fD, lk = best.x
        lk = float(np.clip(lk, LK_LO, LK_HI))
        vm, info = self.vmod_c(y, fD, 10 ** lk, n)
        tot, inc, chi_data = self.chi2_given_v(vm, y, fD, return_i=True)
        return dict(chi2=float(tot), chi2_data=float(chi_data), y=float(y), Yd=float(0.5 * 10 ** y),
                    fD=float(fD), inc=float(inc), log10_kappa0=lk, kappa0=10 ** lk,
                    at_lower=bool(lk <= LK_LO + 1e-3), at_upper=bool(lk >= LK_HI - 1e-3),
                    newton=[float(info[0]), int(info[1]), float(info[2])], runs=runs,
                    vmod=[float(v) for v in vm])


def wide_starts(r, n):
    """Pass 2 (added after the optimiser check found NGC4013 n=0 trapped at the lower bound):
    starts spanning the whole kappa0 range, from the grid fits at kappa0 = 3 and 0.03."""
    hi = r["models"][f"n{n}_k3.0"]
    lo = r["models"][f"n{n}_k0.03"]
    return [(hi["y"], hi["fD"], np.log10(30.0)), (hi["y"], hi["fD"], 1.0), (lo["y"], lo["fD"], -2.0)]


def grid_starts(r, n, extra=False, sD=0.1):
    m = sorted(((r["models"][f"n{n}_k{k}"]["chi2"], k) for k in KAPPAS))
    st = []
    for c, k in m[:2]:
        mm = r["models"][f"n{n}_k{k}"]
        st.append((mm["y"], mm["fD"], np.log10(k)))
    if extra:
        c, k = m[0]
        mm = r["models"][f"n{n}_k{k}"]
        lk = np.log10(k)
        st = [(mm["y"] + 0.15, max(0.25, mm["fD"] - sD), lk + 0.7),
              (mm["y"] - 0.15, mm["fD"] + sD, lk - 0.7),
              (0.0, 1.0, -1.0), (0.0, 1.0, 0.5)]
    return st


def run(name, tab, extra=False, wide=False):
    t0 = time.time()
    r = json.load(open(f"{HERE}/results/{name}.json"))
    g = GalaxyCont(name, tab[name])
    out = dict(name=name, cls=r["cls"], Mb=r["Mb"], npts=r["npts"], chi2_law=r["law"]["chi2"])
    for n in NS:
        g.xcache = {}
        st = wide_starts(r, n) if wide else grid_starts(r, n, extra, g.sD)
        out[f"n{n}"] = g.fit_c(n, st)
        kb = min(KAPPAS, key=lambda k: r["models"][f"n{n}_k{k}"]["chi2"])
        out[f"n{n}"]["grid_best_kappa"] = kb
        out[f"n{n}"]["grid_best_chi2"] = r["models"][f"n{n}_k{kb}"]["chi2"]
    out["time"] = time.time() - t0
    return out


if __name__ == "__main__":
    w, nw = int(sys.argv[1]), int(sys.argv[2])
    extra = len(sys.argv) > 3 and sys.argv[3] == "1"
    wide = len(sys.argv) > 3 and sys.argv[3] == "2"
    od = os.path.join(HERE, "results_cont_extra" if extra else ("results_cont_wide" if wide else "results_cont"))
    os.makedirs(od, exist_ok=True)
    tab, names = sample()
    if extra:
        rng = np.random.default_rng(1092)
        names = sorted(rng.choice(names, 10, replace=False))
    if len(sys.argv) > 4:
        names = sys.argv[4].split(",")
    for j, name in enumerate(names):
        if j % nw != w:
            continue
        fn = os.path.join(od, f"{name}.json")
        if os.path.exists(fn):
            continue
        res = run(name, tab, extra, wide)
        with open(fn + ".part", "w") as f:
            json.dump(res, f)
        os.replace(fn + ".part", fn)
        print(name, res["cls"], "law", round(res["chi2_law"], 2),
              " ".join(f"n{n}: k={res[f'n{n}']['kappa0']:.3g} d={res[f'n{n}']['chi2'] - res['chi2_law']:+.1f}"
                       f" (grid {res[f'n{n}']['grid_best_chi2'] - res['chi2_law']:+.1f})" for n in NS),
              f"{res['time']:.0f}s", flush=True)
