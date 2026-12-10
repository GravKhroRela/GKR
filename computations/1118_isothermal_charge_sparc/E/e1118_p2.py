"""
Dossier 1118 / E, amendment A1 -- fast version (vectorised fixed-step RK4 over parameter sets).
Same model as e1118_p.py: g_eff = (1-eta) g_c + g_b - V'(g_c) on the charge,
rho_c = rho0 exp[-int g_eff dr/sigma^2]; baryons see V^2 = Vbar^2 + G M_c/r.
"""
import numpy as np, sys, csv
from scipy.optimize import minimize
sys.path.insert(0, "/home/claude/gkr/dossier_1118/E")
import e1118 as e

G, a0 = e.G, e.a0
NSTEP = 300


def Vp(p):
    p = np.minimum(p, a0 * (1 - 1e-6))
    return 2 * p * ((1 - p / a0) ** -0.5 - 1)


class PBfast:
    def __init__(self, r, vb2):
        self.r = r
        vb2c = np.clip(vb2, 0, None)
        xf = np.linspace(np.log(1e-3 * r[0]), np.log(1.02 * r[-1]), 2 * NSTEP + 1)
        rf = np.exp(xf)
        v2 = np.interp(rf, r, vb2c)
        v2 = np.where(rf < r[0], vb2c[0] * (rf / r[0]) ** 2, v2)
        self.xf, self.rf, self.gbf = xf, rf, v2 / rf
        self.h = xf[2] - xf[0]

    def run(self, lrho0, s2, eta):
        """lrho0, s2 arrays (same shape) -> V_c^2 of the charge at data radii, shape (K, N)."""
        lrho0 = np.atleast_1d(lrho0).astype(float); s2 = np.broadcast_to(s2, lrho0.shape).astype(float)
        rf, gbf, h = self.rf, self.gbf, self.h
        r0 = rf[0]
        M = 4 / 3 * np.pi * r0**3 * 10**lrho0
        lr = lrho0 * np.log(10)
        Ms = np.empty((NSTEP + 1, lrho0.size)); Ms[0] = M

        def f(j, M, lr):
            r = rf[j]
            gc = G * M / r**2
            geff = (1 - eta) * gc + gbf[j] - Vp(gc)
            return 4 * np.pi * r**3 * np.exp(np.clip(lr, -300, 300)), -r * geff / s2
        for i in range(NSTEP):
            j = 2 * i
            k1M, k1l = f(j, M, lr)
            k2M, k2l = f(j + 1, M + 0.5 * h * k1M, lr + 0.5 * h * k1l)
            k3M, k3l = f(j + 1, M + 0.5 * h * k2M, lr + 0.5 * h * k2l)
            k4M, k4l = f(j + 2, M + h * k3M, lr + h * k3l)
            M = M + h / 6 * (k1M + 2 * k2M + 2 * k3M + k4M)
            lr = np.clip(lr + h / 6 * (k1l + 2 * k2l + 2 * k3l + k4l), -300, 300)
            Ms[i + 1] = M
        xs = self.xf[::2]
        Mi = np.array([np.interp(np.log(self.r), xs, Ms[:, k]) for k in range(lrho0.size)])
        return G * Mi / self.r


def fit(name, m, d, eta=0.0, floor=0.0):
    vb2 = e.vbar2(d, e.UD, e.UB)
    Mb = e.baryon_mass(m, d, e.UD, e.UB)
    pb = PBfast(d["r"], vb2)
    sB = np.sqrt((1 - eta) / 2 * np.sqrt(G * Mb * a0))
    lsB = np.log10(sB)
    e2 = d["e"] ** 2 + (floor * d["v"]) ** 2

    def chis(lr, ls):
        lr = np.atleast_1d(lr).astype(float); ls = np.broadcast_to(ls, lr.shape)
        v2 = pb.run(lr, 10 ** (2 * ls), eta)
        v = np.sqrt(np.clip(vb2[None, :] + v2, 0, None))
        c = np.sum((v - d["v"][None, :]) ** 2 / e2, axis=1)
        c[~np.isfinite(c)] = 1e30
        c[np.max(v2, axis=1) > (10 * np.max(d["v"])) ** 2] = 1e30   # runaway beyond the barrier: inadmissible
        return c

    def profile(lsv):
        """min over rho0 of chi2 for each sigma in lsv, including the approach to the critical rho0."""
        lsv = np.atleast_1d(lsv)
        lg = np.linspace(2, 11, 181)
        LS, LR = np.meshgrid(lsv, lg, indexing="ij")
        C = chis(LR.ravel(), LS.ravel()).reshape(LS.shape)
        best = C.min(axis=1); arg = lg[np.argmin(C, axis=1)]
        bad = C >= 1e29
        has = bad.any(axis=1)
        if has.any():
            j = np.argmax(bad, axis=1)
            lo = np.where(j > 0, lg[np.maximum(j - 1, 0)], lg[0]); hi = lg[j]
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                cm = chis(mid, lsv)
                ok = cm < 1e29
                lo = np.where(ok, mid, lo); hi = np.where(ok, hi, mid)
            for k in range(1, 12):
                lr = lo - (hi - lo) * 0 - 10.0 ** (-k)
                cm = chis(np.maximum(lr, 2.0), lsv)
                upd = has & (cm < best)
                best = np.where(upd, cm, best); arg = np.where(upd, lr, arg)
            cm = chis(lo, lsv); upd = has & (cm < best)
            best = np.where(upd, cm, best); arg = np.where(upd, lo, arg)
        return best, arg

    b1, a1 = profile(np.array([lsB]))
    chiP1 = float(b1[0])
    lsg = np.linspace(lsB - 0.6, lsB + 0.5, 45)
    bb, aa = profile(lsg)
    k = int(np.argmin(bb))
    lo_, hi_ = lsg[max(k - 1, 0)], lsg[min(k + 1, 44)]
    fine = np.linspace(lo_, hi_, 41)
    bf, af = profile(fine)
    kk = int(np.argmin(bf))
    return dict(name=name, N=len(d["r"]), Mb=Mb, sB=sB, chi_P1=chiP1, chi_P2=float(bf[kk]),
                sP2=10 ** fine[kk], lrho2=float(af[kk]), lrho1=float(a1[0]))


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
