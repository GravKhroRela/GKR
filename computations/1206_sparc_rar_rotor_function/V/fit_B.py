"""Mode B: Y_disk, Y_bul free per galaxy, log-normal prior (0.1 dex) around 0.5 / 0.7.

Profile likelihood: for given global parameters (a, [eta], sigma_int), each galaxy's
(dd, db) = (log10 Yd/0.5, log10 Yb/0.7) is set to its maximum of
    lnL_gal = sum_pts lnN(lgobs | model(lgbar(Y)), s_obs^2 + s_int^2) - (dd^2 + db^2)/(2*0.1^2)
(prior normalisation constant omitted; it is the same for all models).
Per-galaxy maximisation: coarse grid (21 x 21 over +-0.5 dex; 21 x 1 without bulge)
followed by vectorised damped Newton steps (numerical derivatives) -> smooth profile.
Global parameters: Nelder-Mead on the profiled lnL; errors from a numerical Hessian
of the profiled lnL.  Points: those with g_bar > 0 for every Y on the grid.
"""
import time

import numpy as np
from scipy.optimize import minimize

from rar_core import select, CONV, model_log_gobs

t0 = time.time()
D, _ = select(verbose=True)
R = D["R"]
VG = D["Vgas"] * np.abs(D["Vgas"]) / R * CONV
VD = D["Vdisk"] * np.abs(D["Vdisk"]) / R * CONV
VB = D["Vbul"] * np.abs(D["Vbul"]) / R * CONV
# keep points with g_bar > 0 at the smallest Y of the grid (and above)
ymin = 10 ** -0.5
keep = (VG + 0.5 * ymin * VD + 0.7 * ymin * VB) > 0
print(f"points removed (g_bar<=0 somewhere on the Y grid): {np.sum(~keep)}")
VG, VD, VB = VG[keep], VD[keep], VB[keep]
lgo = D["lgobs"][keep]
so2 = D["sig_obs"][keep] ** 2
gal = D["gal"][keep]
NG = gal.max() + 1
hasb = np.array([np.any(VB[gal == k] != 0) for k in range(NG)])
print(f"N points = {len(lgo)}, N galaxies = {NG}, with bulge = {hasb.sum()}")
PRI = 0.1
MODELS = {"H1": 2, "H2": 3, "M": 2, "S": 2}


def unpack(name, p):
    a = 10.0 ** p[0]
    sig = 10.0 ** p[1]
    eta = 10.0 ** p[2] if name == "H2" else 1.0
    return a, eta, sig


def gal_negll(name, p, dd, db):
    """-lnL per galaxy (array NG) for per-galaxy offsets dd, db (arrays NG)."""
    a, eta, sig = unpack(name, p)
    ud = 0.5 * 10 ** dd[gal]
    ub = 0.7 * 10 ** db[gal]
    gb = VG + ud * VD + ub * VB
    gb = np.maximum(gb, 1e-30)
    r = lgo - model_log_gobs(name, np.log10(gb), a, eta)
    v = so2 + sig * sig
    t = 0.5 * (r * r / v + np.log(2 * np.pi * v))
    return np.bincount(gal, t, minlength=NG) + 0.5 * (dd ** 2 + db ** 2) / PRI ** 2


grid = np.linspace(-0.5, 0.5, 21)


def profile(name, p, return_y=False):
    # coarse grid
    best = np.full(NG, np.inf)
    bd = np.zeros(NG)
    bb = np.zeros(NG)
    for gd in grid:
        for gbb in grid:
            dbv = np.where(hasb, gbb, 0.0)
            if gbb != 0.0 and not hasb.any():
                continue
            f = gal_negll(name, p, np.full(NG, gd), dbv)
            better = f < best
            best = np.where(better, f, best)
            bd = np.where(better, gd, bd)
            bb = np.where(better, dbv, bb)
    # damped Newton refinement, all galaxies in parallel
    h = 2e-3
    dd, db = bd.copy(), bb.copy()
    f0 = best
    for it in range(12):
        fpp = gal_negll(name, p, dd + h, db)
        fmm = gal_negll(name, p, dd - h, db)
        gpp = gal_negll(name, p, dd, db + h)
        gmm = gal_negll(name, p, dd, db - h)
        fx = (fpp - fmm) / (2 * h)
        fy = (gpp - gmm) / (2 * h)
        fxx = (fpp - 2 * f0 + fmm) / h ** 2
        fyy = (gpp - 2 * f0 + gmm) / h ** 2
        fxy = (gal_negll(name, p, dd + h, db + h) - gal_negll(name, p, dd + h, db - h)
               - gal_negll(name, p, dd - h, db + h) + gal_negll(name, p, dd - h, db - h)) / (4 * h * h)
        fyy = np.where(hasb, fyy, 1.0)
        fy = np.where(hasb, fy, 0.0)
        fxy = np.where(hasb, fxy, 0.0)
        det = fxx * fyy - fxy ** 2
        posdef = (fxx > 0) & (det > 0)
        sx = np.where(posdef, -(fyy * fx - fxy * fy) / np.where(posdef, det, 1), -0.01 * np.sign(fx))
        sy = np.where(posdef, -(fxx * fy - fxy * fx) / np.where(posdef, det, 1), -0.01 * np.sign(fy))
        sx = np.clip(sx, -0.1, 0.1)
        sy = np.clip(sy, -0.1, 0.1)
        lam = np.ones(NG)
        for _ in range(6):  # backtracking per galaxy
            f1 = gal_negll(name, p, dd + lam * sx, db + lam * sy)
            ok = f1 <= f0
            if ok.all():
                break
            lam = np.where(ok, lam, 0.5 * lam)
        f1 = gal_negll(name, p, dd + lam * sx, db + lam * sy)
        acc = f1 <= f0
        dd = np.where(acc, dd + lam * sx, dd)
        db = np.where(acc, db + lam * sy, db)
        f0 = np.where(acc, f1, f0)
    if return_y:
        return f0.sum(), dd, db
    return f0.sum()


def fit(name, p0):
    r = minimize(lambda p: profile(name, p), p0, method="Nelder-Mead",
                 options=dict(xatol=1e-5, fatol=1e-6, maxiter=600, maxfev=600))
    return r


def hessian_err(name, p, h=5e-3):
    n = len(p)
    H = np.zeros((n, n))
    f = lambda q: profile(name, q)
    f0 = f(p)
    E = np.eye(n) * h
    for i in range(n):
        H[i, i] = (f(p + E[i]) - 2 * f0 + f(p - E[i])) / h ** 2
        for j in range(i + 1, n):
            H[i, j] = H[j, i] = (f(p + E[i] + E[j]) - f(p + E[i] - E[j])
                                 - f(p - E[i] + E[j]) + f(p - E[i] - E[j])) / (4 * h * h)
    C = np.linalg.inv(H)
    return np.sqrt(np.diag(C)), C


pA = np.load("fitA_params.npy", allow_pickle=True).item()
edges = np.arange(-12.5, -7.99, 0.5)
results = {}
for name in MODELS:
    tt = time.time()
    p0 = np.array(pA[name], float)
    p0[1] = np.log10(0.10)
    r = fit(name, p0)
    # restart once from the optimum to guard against NM stalls
    r2 = fit(name, r.x)
    if r2.fun < r.fun:
        r = r2
    err, C = hessian_err(name, r.x)
    nll, dd, db = profile(name, r.x, return_y=True)
    a, eta, sig = unpack(name, r.x)
    k = MODELS[name]
    results[name] = dict(p=r.x, lnL=-nll, AIC=2 * k + 2 * nll)
    print(f"\n[{name}] (B) max lnL = {-nll:.3f}  AIC(globals only, k={k}) = {2*k+2*nll:.3f}"
          f"   [{time.time()-tt:.0f} s, {r.nfev} evals]")
    print(f"   a = ({a*1e10:.4f} +- {a*1e10*np.log(10)*err[0]:.4f}) e-10 m/s^2 (Hessian of profile)")
    if name == "H2":
        print(f"   eta = {eta:.4f} +- {eta*np.log(10)*err[2]:.4f};  corr(log a, log eta) = "
              f"{C[0,2]/np.sqrt(C[0,0]*C[2,2]):.3f}")
    print(f"   sigma_int = {sig:.4f} +- {sig*np.log(10)*err[1]:.4f} dex")
    print(f"   per-galaxy log10(Yd/0.5): mean {dd.mean():+.4f}, median {np.median(dd):+.4f}, "
          f"std {dd.std():.4f}, at |.|>0.45: {np.sum(np.abs(dd)>0.45)}")
    print(f"   per-galaxy log10(Yb/0.7) (bulge gal.): mean {db[hasb].mean():+.4f}, "
          f"std {db[hasb].std():.4f}")
    # residuals with best-fit Y
    gb = VG + 0.5 * 10 ** dd[gal] * VD + 0.7 * 10 ** db[gal] * VB
    lgb = np.log10(gb)
    res = lgo - model_log_gobs(name, lgb, a, eta)
    print("   binned residuals (log g_bar(best Y) bin, N, median, err(median), mean):")
    rng = np.random.default_rng(2)
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (lgb >= lo) & (lgb < hi)
        if m.sum() == 0:
            continue
        bs = [np.median(rng.choice(res[m], m.sum())) for _ in range(300)]
        print(f"     [{lo:6.2f},{hi:6.2f})  N={m.sum():4d}  med={np.median(res[m]):+.4f} +- "
              f"{np.std(bs):.4f}  mean={res[m].mean():+.4f}")

best = max(v["lnL"] for v in results.values())
amin = min(v["AIC"] for v in results.values())
print("\nSummary mode B (lnL includes the Y prior penalty; same nuisance set for all models)")
print(" model    lnL       dlnL(best)   AIC       dAIC")
for n, v in results.items():
    print(f"  {n:3s}  {v['lnL']:10.3f}  {v['lnL']-best:+8.3f}  {v['AIC']:10.3f}  {v['AIC']-amin:+8.3f}")
print(f"\nLikelihood ratio 2*dlnL(H2-H1) = {2*(results['H2']['lnL']-results['H1']['lnL']):.3f}")

# profile of eta for H2 (a, sigma re-optimised) at a few values
print("\nProfile of eta (H2, mode B): eta, -2 dlnL")
pb = results["H2"]["p"]
for le in np.log10([0.85, 0.9, 0.95, 1.0, 1.05, 1.1]):
    r = minimize(lambda q: profile("H2", np.array([q[0], q[1], le])), pb[:2],
                 method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-6, maxfev=200))
    print(f"   eta={10**le:.3f}  -2dlnL={2*(r.fun + results['H2']['lnL']):8.3f}  "
          f"a={10**r.x[0]*1e10:.4f}e-10")
print(f"\nelapsed {time.time()-t0:.1f} s")
