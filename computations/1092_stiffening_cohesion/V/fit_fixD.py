"""Addendum B (study 1092), verifier V: continuous free log10(kappa0) per galaxy with the DISTANCE
FIXED at the SPARC catalogue value (f_D = 1). Inclination (minimised exactly inside chi2, same prior)
and Upsilon_disk (same prior, Yb = 1.4 Yd) stay free.
Model: kappa(q) = kappa0 * U1''(q)^n, n in {2, 0}; log10 kappa0 free in [-3, log10 30].
The law alone (kappa0 = 0) is refitted the same way (f_D = 1, y and i free).
Optimisation, per n:
  1. profile scan: log10 kappa0 on a fixed list (-3 ... log10 30, 0.5 dex steps, plus -1 and log10 30
     exactly), y minimised at each node (bounded Brent + coarse scan guard);
  2. 2D Nelder-Mead (y, log10 kappa0) + one restart, from the 3 best profile nodes, and always from the
     best node with log10 kappa0 >= 1 and the best node with log10 kappa0 <= -1.5 (bimodality);
  final = best of everything (profile nodes included).
Usage: python3 fit_fixD.py WORKER NWORKERS [names,comma,separated]
Writes results_fixD/<galaxy>.json (skips galaxies already done)."""
import sys, os, json, time
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from gkrsolver import A0, Problem, law_x
from fit import Galaxy, sample

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results_fixD")
LK_LO, LK_HI = -3.0, float(np.log10(30.0))
NS = [2, 0]
PROFILE = [-3.0, -2.5, -2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, LK_HI]
FD = 1.0


class GalaxyFixD(Galaxy):
    def vmod_k(self, y, lk, n):
        Yd = 0.5 * 10 ** y
        if lk is None:  # law alone
            gb = self.ggas + Yd * self.gstar
            q = A0 * law_x(gb / A0)
            return np.sqrt(np.maximum((gb + q) * self.r * FD, 0.0)), None
        gbg = self.Ggas + Yd * self.Gstar
        P = Problem(self.rg * FD, gbg / A0, 10 ** lk, n)
        x, E, it, gn = P.solve(x0=self.xcache.get(n))
        self.xcache[n] = x
        q = A0 * x[self.idx]
        gb = gbg[self.idx]
        return np.sqrt(np.maximum((gb + q) * self.r * FD, 0.0)), (E, it, gn)

    def obj(self, y, lk, n):
        if abs(y) > 1.5:
            return 1e12
        if lk is not None:
            lk = float(np.clip(lk, LK_LO, LK_HI))
        vm, _ = self.vmod_k(y, lk, n)
        return self.chi2_given_v(vm, y, FD)

    def prof_y(self, lk, n):
        """min over y at fixed log10 kappa0 (lk=None: law)."""
        f = lambda y: self.obj(y, lk, n)
        ys = np.linspace(-0.5, 0.5, 6)
        fs = [f(y) for y in ys]
        j = int(np.argmin(fs))
        lo, hi = ys[max(j - 1, 0)] - (0.3 if j == 0 else 0), ys[min(j + 1, 5)] + (0.3 if j == 5 else 0)
        r = minimize_scalar(f, bounds=(lo, hi), method="bounded", options={"xatol": 1e-4})
        if r.fun < fs[j]:
            return float(r.x), float(r.fun)
        return float(ys[j]), float(fs[j])

    def details(self, y, lk, n):
        vm, info = self.vmod_k(y, lk, n)
        tot, inc, chi_data = self.chi2_given_v(vm, y, FD, return_i=True)
        d = dict(chi2=float(tot), chi2_data=float(chi_data), y=float(y), Yd=float(0.5 * 10 ** y), fD=FD,
                 inc=float(inc), vmod=[float(v) for v in vm])
        if lk is not None:
            d.update(log10_kappa0=float(lk), kappa0=float(10 ** lk),
                     at_lower=bool(lk <= LK_LO + 1e-3), at_upper=bool(lk >= LK_HI - 1e-3),
                     newton=[float(info[0]), int(info[1]), float(info[2])])
        return d

    def fit_n(self, n):
        self.xcache = {}
        prof = []
        for lk in PROFILE:
            y, c = self.prof_y(lk, n)
            prof.append(dict(lk=lk, y=y, chi2=c))
        order = sorted(range(len(prof)), key=lambda j: prof[j]["chi2"])
        st = order[:3]
        hi = min((j for j in range(len(prof)) if prof[j]["lk"] >= 1.0), key=lambda j: prof[j]["chi2"])
        lo = min((j for j in range(len(prof)) if prof[j]["lk"] <= -1.5), key=lambda j: prof[j]["chi2"])
        for j in (hi, lo):
            if j not in st:
                st.append(j)
        best = (prof[order[0]]["chi2"], prof[order[0]]["y"], prof[order[0]]["lk"])
        runs = []
        f = lambda p: self.obj(p[0], p[1], n)
        for j in st:
            s = np.array([prof[j]["y"], prof[j]["lk"]])
            res = minimize(f, s, method="Nelder-Mead", options={
                "xatol": 2e-4, "fatol": 2e-4, "maxfev": 500,
                "initial_simplex": np.array([s, s + [0.05, 0], s + [0, 0.25]])})
            s2 = res.x.copy()
            res2 = minimize(f, s2, method="Nelder-Mead", options={
                "xatol": 2e-4, "fatol": 2e-4, "maxfev": 500,
                "initial_simplex": np.array([s2, s2 + [0.03, 0], s2 + [0, -0.1]])})
            if res2.fun < res.fun:
                res = res2
            lkr = float(np.clip(res.x[1], LK_LO, LK_HI))
            runs.append(dict(start_lk=prof[j]["lk"], chi2=float(res.fun), lk=lkr, y=float(res.x[0])))
            if res.fun < best[0]:
                best = (float(res.fun), float(res.x[0]), lkr)
        d = self.details(best[1], best[2], n)
        d["profile"] = prof
        d["runs"] = runs
        # chi2 at the bound kappa0 = 30 and at kappa0 = 0.1 (y and i re-optimised)
        pmap = {round(p["lk"], 6): p for p in prof}
        d["chi2_k30"] = pmap[round(LK_HI, 6)]["chi2"]
        d["chi2_k0p1"] = pmap[-1.0]["chi2"]
        return d


def run(name, tab):
    t0 = time.time()
    r = json.load(open(f"{HERE}/results/{name}.json"))
    g = GalaxyFixD(name, tab[name])
    out = dict(name=name, cls=r["cls"], Mb=r["Mb"], npts=r["npts"], D=r["D"], eD=r["eD"],
               chi2_law_Dfree=r["law"]["chi2"])
    y, c = g.prof_y(None, 0)
    out["law"] = g.details(y, None, 0)
    for n in NS:
        out[f"n{n}"] = g.fit_n(n)
    out["time"] = time.time() - t0
    return out


if __name__ == "__main__":
    w, nw = int(sys.argv[1]), int(sys.argv[2])
    os.makedirs(OUT, exist_ok=True)
    tab, names = sample()
    if len(sys.argv) > 3:
        names = sys.argv[3].split(",")
    for j, name in enumerate(names):
        if j % nw != w:
            continue
        fn = os.path.join(OUT, f"{name}.json")
        if os.path.exists(fn):
            continue
        res = run(name, tab)
        with open(fn + ".part", "w") as f:
            json.dump(res, f)
        os.replace(fn + ".part", fn)
        print(name, res["cls"], "law", round(res["law"]["chi2"], 2),
              " ".join(f"n{n}: k={res[f'n{n}']['kappa0']:.3g} d={res[f'n{n}']['chi2'] - res['law']['chi2']:+.1f}"
                       f" [30-0.1: {res[f'n{n}']['chi2_k30'] - res[f'n{n}']['chi2_k0p1']:+.1f}]" for n in NS),
              f"{res['time']:.0f}s", flush=True)
