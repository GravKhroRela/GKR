"""
Dossier 1118 / E, amendment A1 -- author's partial-support, collisionless charge.
Force on the charge (inward positive): g_eff = (1-eta) g_c + g_b - V'(g_c),  g_c = G M_c/r^2.
rho_c = rho0 exp[-int_0^r g_eff dr / sigma^2]. Baryons see V^2 = Vbar^2 + G M_c/r.
P2: rho0, sigma free. P1: sigma^2 = ((1-eta)/2) sqrt(G M_b a0).
"""
import numpy as np, sys, csv
from scipy.integrate import odeint
from scipy.optimize import minimize, minimize_scalar
sys.path.insert(0, "/home/claude/gkr/dossier_1118/E")
import e1118 as e

G, a0 = e.G, e.a0


def Vp(p):
    p = np.minimum(p, a0 * (1 - 1e-9))
    return 2 * p * ((1 - p / a0) ** -0.5 - 1)


class PB:
    def __init__(self, r, vb2):
        self.r = r
        r1, rl = r[0], r[-1]
        vb2c = np.clip(vb2, 0, None)
        self.x = np.linspace(np.log(1e-3 * r1), np.log(1.02 * rl), 400)
        rr = np.exp(self.x)
        v2 = np.interp(rr, r, vb2c)
        v2 = np.where(rr < r1, vb2c[0] * (rr / r1) ** 2, v2)
        self.gbx = v2 / rr

    def vc2(self, lrho0, s2, eta):
        gbx, X = self.gbx, self.x

        def rhs(y, x):
            r = np.exp(x)
            M, lr = y
            gc = G * M / r**2
            gb = np.interp(x, X, gbx)
            geff = (1 - eta) * gc + gb - Vp(gc)
            return [4 * np.pi * r**3 * np.exp(min(lr, 200.0)), -r * geff / s2]
        r0 = np.exp(X[0])
        y0 = [4 / 3 * np.pi * r0**3 * 10**lrho0, lrho0 * np.log(10)]
        sol = odeint(rhs, y0, X, rtol=1e-7, atol=[1e-8 * y0[0] + 1e-30, 1e-9], mxstep=20000)
        M = np.interp(np.log(self.r), X, sol[:, 0])
        return G * M / self.r


def fit(name, m, d, eta=0.0, floor=0.0):
    vb2 = e.vbar2(d, e.UD, e.UB)
    Mb = e.baryon_mass(m, d, e.UD, e.UB)
    pb = PB(d["r"], vb2)
    sB = np.sqrt((1 - eta) / 2 * np.sqrt(G * Mb * a0))
    def chi(lr, ls):
        v = np.sqrt(np.clip(vb2 + pb.vc2(lr, 10**(2 * ls), eta), 0, None))
        return e.chi2(v, d, floor)
    # P1
    lsB = np.log10(sB)
    grid = np.linspace(2, 11, 37); cs = [chi(g, lsB) for g in grid]; i = int(np.argmin(cs))
    o1 = minimize_scalar(lambda lr: chi(lr, lsB), bounds=(grid[max(i - 1, 0)], grid[min(i + 1, 36)]),
                         method="bounded", options=dict(xatol=1e-3))
    # P2
    best = (np.inf, None)
    for ls in np.linspace(lsB - 0.5, lsB + 0.4, 10):
        for lr in np.linspace(2, 11, 19):
            c = chi(lr, ls)
            if c < best[0]:
                best = (c, (lr, ls))
    o2 = minimize(lambda p: chi(*p), best[1], method="Nelder-Mead",
                  options=dict(xatol=1e-3, fatol=1e-3, maxiter=400))
    return dict(name=name, N=len(d["r"]), Mb=Mb, sB=sB, chi_P1=o1.fun, chi_P2=o2.fun,
                sP2=10**o2.x[1], lrho2=o2.x[0])


def main(eta=0.0, floor=0.0):
    M = e.read_master()
    sel = sorted(n for n, m in M.items() if m["Q"] <= 2 and m["inc"] >= 30)
    rows = []
    for k, n in enumerate(sel):
        d = e.read_rot(n)
        if len(d["r"]) < 5:
            continue
        rows.append(fit(n, M[n], d, eta, floor))
        if k % 25 == 0:
            print(k, n, flush=True)
    tag = f"eta{int(eta*10)}" + ("" if floor == 0 else f"_floor{int(floor*100)}")
    with open(f"{e.OUT}/e1118_P_{tag}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print("done", tag, len(rows))
