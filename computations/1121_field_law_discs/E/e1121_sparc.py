"""
1121 / E -- Q4/Q5: SPARC test of the field-law (sheet) prediction.
Per point: x = g_b/a0, Y = 2 pi G Sigma_thin / g_bR,
  predicted  D = c * log10[nu(g_b sqrt(1+Y^2)) / nu(g_b)]   (c from solver calibration)
  observed   r = log10(g_obs) - log10(g_loc),  g_loc = nu(g_b) g_b.
Sigma_thin = Upsilon_d * SBdisk + Sigma_gas (bulge treated as thick: no jump).
Sigma_gas: exponential disc of mass 1.33 M_HI, scale fitted to V_gas (Freeman).
"""
import numpy as np, sys, csv
from scipy.special import i0, i1, k0, k1
from scipy.optimize import minimize_scalar, brentq, minimize
G = 4.30091e-6; a0 = 1.132e-10 * 3.0857e19 / 1e6
DATA = "/home/claude/depot_gkr/data/sparc"
OUT = "/home/claude/gkr/dossier_1121/E"

def Vp(p): return 2 * p * ((1 - p / a0) ** -0.5 - 1)
_xg = np.geomspace(1e-6, 1e4, 4000) * a0
_qg = np.array([brentq(lambda p: Vp(p) - x, 0, a0 * (1 - 1e-15)) for x in _xg])
def qinv(x): return np.interp(np.log(np.maximum(x, _xg[0])), np.log(_xg), _qg)
def nu(x): return 1 + qinv(x) / np.maximum(x, 1e-30)

def read_master():
    M = {}
    for ln in open(f"{DATA}/SPARC_Lelli2016c.mrt").read().splitlines():
        t = ln.split()
        if len(t) < 18: continue
        try:
            M[t[0]] = dict(D=float(t[2]), inc=float(t[5]), L=float(t[7]) * 1e9, MHI=float(t[13]) * 1e9, Q=int(t[17]))
        except ValueError:
            pass
    return M

def freeman_v2(R, M, Rd):
    u = R / (2 * Rd)
    return 2 * G * M / Rd * u**2 * (i0(u) * k0(u) - i1(u) * k1(u))

def gas_sigma(d, Mg):
    R, vg = d[:, 0], d[:, 3]
    w = R > 0.3 * R.max()
    if Mg <= 0 or w.sum() < 2:
        return np.zeros_like(R)
    f = lambda lRg: np.sum((vg[w] * np.abs(vg[w]) - freeman_v2(R[w], Mg, 10**lRg)) ** 2)
    o = minimize_scalar(f, bounds=(-1, 2), method="bounded")
    Rg = 10**o.x
    return Mg / (2 * np.pi * Rg**2) * np.exp(-R / Rg)          # Msun/kpc^2

def points(ud=0.5, ub=0.7, gasfac=1.0, c=1.0, incl_bulge=False):
    M = read_master(); rows = []
    for n, m in M.items():
        if m["Q"] > 2 or m["inc"] < 30: continue
        try:
            d = np.loadtxt(f"{DATA}/rotmod/{n}_rotmod.dat", comments="#")
        except OSError:
            continue
        if d.ndim < 2 or len(d) < 5: continue
        R, V, eV, vg, vd, vb, SBd, SBb = d.T
        vb2 = vg * np.abs(vg) + ud * vd * np.abs(vd) + ub * vb * np.abs(vb)
        gb = vb2 / R
        Sg = gasfac * gas_sigma(d, 1.33 * m["MHI"])
        Sig = ud * SBd * 1e6 + Sg + (ub * SBb * 1e6 if incl_bulge else 0)
        hasb = np.any(vb > 0)
        ok = gb > 0
        for j in np.where(ok)[0]:
            x = gb[j]; Y = 2 * np.pi * G * Sig[j] / x
            Dp = c(x / a0, Y) if callable(c) else c * np.log10(nu(x * np.sqrt(1 + Y**2)) / nu(x))
            gobs = V[j]**2 / R[j]
            r = np.log10(gobs) - np.log10(nu(x) * x)
            el = 2 * eV[j] / max(V[j], 1) / np.log(10)
            th = R[j] / m["D"] * 206.265   # arcsec
            rows.append((n, R[j], R[j] / R.max(), x / a0, Y, Dp, r, el, th, m["D"], hasb, j, len(R)))
    return rows

def analyse(rows, label, out):
    names = np.array([r[0] for r in rows]); A = np.array([r[1:10] for r in rows], float)
    R, frac, x, Y, Dp, r, el, th, D = A.T
    hasb = np.array([r[10] for r in rows]); jj = np.array([r[11] for r in rows]); nn = np.array([r[12] for r in rows])
    gal = np.unique(names)
    def fit(mask, demean):
        rr, dd = r[mask].copy(), Dp[mask].copy(); nm = names[mask]
        if demean:
            for g in np.unique(nm):
                k = nm == g; rr[k] -= rr[k].mean(); dd[k] -= dd[k].mean()
        w = 1 / (el[mask] ** 2 + 0.05 ** 2)
        b = np.sum(w * dd * rr) / np.sum(w * dd * dd) if demean else np.polyfit(dd, rr, 1, w=np.sqrt(w))[0]
        # galaxy bootstrap
        rng = np.random.default_rng(1); bs = []
        ug = np.unique(nm)
        for _ in range(300):
            pick = rng.choice(ug, len(ug))
            idx = np.concatenate([np.where(nm == g)[0] for g in pick])
            if demean:
                bs.append(np.sum(w[idx] * dd[idx] * rr[idx]) / np.sum(w[idx] * dd[idx] ** 2))
            else:
                bs.append(np.polyfit(dd[idx], rr[idx], 1, w=np.sqrt(w[idx]))[0])
        return b, np.std(bs)
    out.append(f"\n== {label}: {len(gal)} galaxies, {len(r)} points")
    for lab, mk in (("all", np.ones_like(r, bool)), ("theta>30''", th > 30), ("D<10 Mpc", D < 10),
                    ("bulgeless", ~hasb), ("with bulge", hasb)):
        if mk.sum() < 50: continue
        b0, s0 = fit(mk, False); b1, s1 = fit(mk, True)
        rho = np.corrcoef(Dp[mk], r[mk])[0, 1]
        out.append(f"  [{lab:11s}] n={mk.sum():4d}  pooled slope={b0:+.2f}±{s0:.2f}  within-galaxy slope={b1:+.2f}±{s1:.2f} ({b1/s1:+.1f}σ)  corr={rho:+.2f}  <D_pred>={Dp[mk].mean():+.3f}")
    # inner vs outer (rising: first 1/3 of points; flat: last 1/3)
    inner = jj < nn / 3; outer = jj >= 2 * nn / 3
    for lab, mk in (("all", np.ones_like(r, bool)), ("bulgeless", ~hasb), ("with bulge", hasb)):
        di, do = [], []; pi, po = [], []
        for g in gal:
            k = (names == g) & mk
            if (k & inner).sum() and (k & outer).sum():
                di.append(r[k & inner].mean() - r[k & outer].mean()); pi.append(Dp[k & inner].mean() - Dp[k & outer].mean())
        di, pi = np.array(di), np.array(pi)
        if len(di) > 5:
            out.append(f"  inner-outer [{lab:10s}] n_gal={len(di)}: observed {di.mean():+.3f}±{di.std()/np.sqrt(len(di)):.3f} (median {np.median(di):+.3f}); predicted {pi.mean():+.3f} (median {np.median(pi):+.3f})")
    # RAR scatter local vs field law
    out.append(f"  RAR scatter: local {np.std(r):.3f} dex ; field-law {np.std(r - Dp):.3f} dex ; mean offset local {r.mean():+.3f}, field {np.mean(r-Dp):+.3f}")
    return

if __name__ == "__main__":
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 0.7
    out = [f"calibration constant c = {c}"]
    for ud, ub, gf in ((0.5, 0.7, 1.0), (0.4, 0.7, 1.0), (0.6, 0.7, 1.0), (0.5, 0.5, 1.0), (0.5, 0.7, 0.5), (0.5, 0.7, 2.0)):
        rows = points(ud, ub, gf, c)
        analyse(rows, f"Ud={ud} Ub={ub} gas x{gf}", out)
    print("\n".join(out))
    open(f"{OUT}/out_e1121_sparc_c{int(c*100)}.txt", "w").write("\n".join(out) + "\n")
