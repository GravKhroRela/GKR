"""Per-galaxy fits (law + 15 stiffening-cohesion models) for verifier V, study 1092.
Usage: python3 fit.py WORKER_INDEX NWORKERS
Writes results/<galaxy>.json (skips galaxies already done)."""
import sys, os, json, time
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from gkrsolver import (A0, read_table, read_rotmod, make_grid, gb_components, Problem, law_x)

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
NG, NU = 2000, 2000
KAPPAS = [0.03, 0.1, 0.3, 1.0, 3.0]
NS = [0, 1, 2]
SIG_Y = 0.1


def sample():
    tab = read_table()
    names = []
    for name, t in sorted(tab.items()):
        f = f"/home/claude/untrusted/sparc/rotmod/{name}_rotmod.dat"
        if not os.path.exists(f):
            continue
        if t["Q"] >= 3 or t["inc"] < 30:
            continue
        d = read_rotmod(name)
        if d.shape[0] < 5:
            continue
        names.append(name)
    return tab, names


class Galaxy:
    def __init__(self, name, t):
        self.name = name
        self.t = t
        d = read_rotmod(name)
        self.r = d[:, 0]
        self.vobs = d[:, 1]
        self.err = np.maximum(d[:, 2], 1.0)
        vg = np.abs(d[:, 3]) * d[:, 3]
        vd = np.abs(d[:, 4]) * d[:, 4] + 1.4 * np.abs(d[:, 5]) * d[:, 5]
        self.ggas = vg / self.r
        self.gstar = vd / self.r            # per unit Yd
        rg, idx = make_grid(self.r, 2.0 * self.r[-1], NG)
        ru = np.linspace(0, 2.0 * self.r[-1], NU + 1)
        hmin = 0.2 * ru[1]
        # add uniform nodes only where they are not too close to existing ones
        j = np.searchsorted(rg, ru)
        j = np.clip(j, 1, rg.size - 1)
        dist = np.minimum(np.abs(rg[j] - ru), np.abs(rg[j - 1] - ru))
        rg = np.union1d(rg, ru[dist > hmin])
        assert np.all(np.diff(rg) > 0)
        self.rg = rg
        self.idx = np.searchsorted(rg, self.r)
        assert np.allclose(rg[self.idx], self.r)
        self.Ggas = gb_components(self.r, self.ggas, rg)
        self.Gstar = gb_components(self.r, self.gstar, rg)
        self.i0 = t["inc"]
        self.si = max(t["einc"], 1.0)
        self.sD = t["eD"] / t["D"]
        self.xcache = {}

    def gb_data(self, y):
        Yd = 0.5 * 10 ** y
        return self.ggas + Yd * self.gstar

    def vmod(self, y, fD, k0, n):
        Yd = 0.5 * 10 ** y
        if k0 == 0:
            gb = self.ggas + Yd * self.gstar
            q = A0 * law_x(gb / A0)
            return np.sqrt(np.maximum((gb + q) * self.r * fD, 0.0)), None
        gbg = (self.Ggas + Yd * self.Gstar)
        P = Problem(self.rg * fD, gbg / A0, k0, n)
        key = (k0, n)
        x0 = self.xcache.get(key)
        x, E, it, gn = P.solve(x0=x0)
        self.xcache[key] = x
        q = A0 * x[self.idx]
        gb = gbg[self.idx]
        return np.sqrt(np.maximum((gb + q) * self.r * fD, 0.0)), (E, it, gn)

    def chi2_given_v(self, vm, y, fD, return_i=False):
        s0 = np.sin(np.radians(self.i0))

        def f(i):
            k = s0 / np.sin(np.radians(i))
            return np.sum(((k * self.vobs - vm) / (k * self.err)) ** 2) + ((i - self.i0) / self.si) ** 2

        res = minimize_scalar(f, bounds=(10.0, 90.0), method="bounded", options={"xatol": 1e-4})
        # guard against multimodality in i: compare with a coarse scan
        best_i, best_f = res.x, res.fun
        for ii in (max(10.0, self.i0 - 3 * self.si), min(90.0, self.i0 + 3 * self.si), 90.0):
            fi = f(ii)
            if fi < best_f - 1e-9:
                r2 = minimize_scalar(f, bounds=(max(10, ii - 5), min(90, ii + 5)), method="bounded",
                                     options={"xatol": 1e-4})
                if r2.fun < best_f:
                    best_i, best_f = r2.x, r2.fun
        tot = best_f + (y / SIG_Y) ** 2 + ((fD - 1.0) / self.sD) ** 2
        if return_i:
            return tot, best_i, best_f - ((best_i - self.i0) / self.si) ** 2
        return tot

    def objective(self, p, k0, n):
        y, fD = p
        if not (0.2 < fD < 5.0) or abs(y) > 1.5:
            return 1e12
        vm, _ = self.vmod(y, fD, k0, n)
        return self.chi2_given_v(vm, y, fD)

    def fit(self, k0, n, starts):
        best = None
        for s in starts:
            res = minimize(self.objective, np.array(s), args=(k0, n), method="Nelder-Mead",
                           options={"xatol": 2e-4, "fatol": 2e-4, "initial_simplex":
                                    np.array([s, [s[0] + 0.05, s[1]], [s[0], s[1] + 0.3 * self.sD + 0.01]]),
                                    "maxfev": 400})
            if best is None or res.fun < best.fun:
                best = res
        y, fD = best.x
        vm, info = self.vmod(y, fD, k0, n)
        tot, inc, chi_data = self.chi2_given_v(vm, y, fD, return_i=True)
        return dict(chi2=float(tot), chi2_data=float(chi_data), y=float(y), Yd=float(0.5 * 10 ** y),
                    fD=float(fD), inc=float(inc), nfev=int(best.nfev),
                    newton=None if info is None else [float(info[0]), int(info[1]), float(info[2])],
                    vmod=[float(v) for v in vm])

    def fit_law(self):
        ys = np.linspace(-0.4, 0.4, 17)
        fs = np.clip(1 + self.sD * np.linspace(-3, 3, 13), 0.21, 4.99)
        best = None
        for y in ys:
            for fD in fs:
                c = self.objective((y, fD), 0, 0)
                if best is None or c < best[0]:
                    best = (c, y, fD)
        return self.fit(0, 0, [(best[1], best[2]), (0.0, 1.0)])


def run_galaxy(name, tab):
    t0 = time.time()
    g = Galaxy(name, tab[name])
    t = tab[name]
    out = dict(name=name, Q=t["Q"], inc_tab=t["inc"], e_inc=t["einc"], D=t["D"], eD=t["eD"],
               L36=t["L"], MHI=t["MHI"], SBdisk=t["SBdisk"],
               Mb=0.5e9 * t["L"] + 1.33e9 * t["MHI"], npts=int(g.r.size),
               r=[float(v) for v in g.r], vobs=[float(v) for v in g.vobs], err=[float(v) for v in g.err])
    v3 = np.median(g.vobs[-3:])
    out["vlast3"] = float(v3)
    out["cls"] = "dwarf" if v3 < 100 else ("LSB" if t["SBdisk"] < 100 else "HSB")
    law = g.fit_law()
    out["law"] = law
    starts_law = (law["y"], law["fD"])
    out["models"] = {}
    for n in NS:
        prev = None
        g.xcache = {}
        for k0 in KAPPAS:
            starts = [starts_law]
            starts.append((0.0, 1.0) if prev is None else (prev["y"], prev["fD"]))
            res = g.fit(k0, n, starts)
            out["models"][f"n{n}_k{k0}"] = res
            prev = res
    out["time"] = time.time() - t0
    return out


if __name__ == "__main__":
    w, nw = int(sys.argv[1]), int(sys.argv[2])
    os.makedirs(OUT, exist_ok=True)
    tab, names = sample()
    # put the T3 galaxies first
    first = ["DDO154", "DDO168", "IC2574", "NGC3109", "NGC2841", "NGC7331"]
    names = [x for x in first if x in names] + [x for x in names if x not in first]
    for j, name in enumerate(names):
        if j % nw != w:
            continue
        fn = os.path.join(OUT, f"{name}.json")
        if os.path.exists(fn):
            continue
        res = run_galaxy(name, tab)
        with open(fn + ".part", "w") as f:
            json.dump(res, f)
        os.replace(fn + ".part", fn)
        print(name, res["cls"], "law", round(res["law"]["chi2"], 2),
              " ".join(f"{k}:{v['chi2']-res['law']['chi2']:+.1f}" for k, v in res["models"].items()),
              f"{res['time']:.0f}s", flush=True)
