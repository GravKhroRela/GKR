"""Mode A: fixed mass-to-light ratios (Y_disk=0.5, Y_bul=0.7)."""
import time

import numpy as np
from scipy.optimize import minimize

from rar_core import select, gbar, model_log_gobs

t0 = time.time()
D, log = select(verbose=True)
gb = gbar(D, 0.5, 0.7)
keep = gb > 0
print(f"points with g_bar<=0 removed: {np.sum(~keep)}; kept {keep.sum()} points, "
      f"{len(np.unique(D['gal'][keep]))} galaxies")
lgb = np.log10(gb[keep])
lgo = D["lgobs"][keep]
so = D["sig_obs"][keep]
gal = D["gal"][keep]
print(f"log10 g_bar range: [{lgb.min():.2f}, {lgb.max():.2f}]")

MODELS = {"H1": 2, "H2": 3, "M": 2, "S": 2}  # number of free params incl. sigma_int


def unpack(name, p):
    a = 10.0 ** p[0]
    sig = 10.0 ** p[1]
    eta = 10.0 ** p[2] if name == "H2" else 1.0
    return a, eta, sig


def lnL(name, p, idx=None):
    a, eta, sig = unpack(name, p)
    if idx is None:
        x, y, s = lgb, lgo, so
    else:
        x, y, s = lgb[idx], lgo[idx], so[idx]
    r = y - model_log_gobs(name, x, a, eta)
    v = s * s + sig * sig
    return -0.5 * np.sum(r * r / v + np.log(2 * np.pi * v))


def fit(name, idx=None, p0=None):
    if p0 is None:
        p0 = [-10.0, -1.0] + ([0.0] if name == "H2" else [])
    best = None
    starts = [p0]
    if idx is None:
        starts += [[-9.7, -0.9] + ([0.05] if name == "H2" else []),
                   [-10.3, -1.2] + ([-0.05] if name == "H2" else [])]
    for s in starts:
        r = minimize(lambda p: -lnL(name, p, idx), s, method="Nelder-Mead",
                     options=dict(xatol=1e-7, fatol=1e-9, maxiter=20000, maxfev=20000))
        if best is None or r.fun < best.fun:
            best = r
    return best


def hessian_err(name, p):
    """1-sigma errors from numerical Hessian of -lnL (in the log10 params)."""
    n = len(p)
    h = 1e-3
    H = np.zeros((n, n))
    f = lambda q: -lnL(name, q)
    for i in range(n):
        for j in range(n):
            ei = np.eye(n)[i] * h
            ej = np.eye(n)[j] * h
            H[i, j] = (f(p + ei + ej) - f(p + ei - ej) - f(p - ei + ej) + f(p - ei - ej)) / (4 * h * h)
    C = np.linalg.inv(H)
    return np.sqrt(np.diag(C)), C


edges = np.arange(-12.5, -7.99, 0.5)


def binned_resid(name, p):
    a, eta, sig = unpack(name, p)
    r = lgo - model_log_gobs(name, lgb, a, eta)
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (lgb >= lo) & (lgb < hi)
        if m.sum() == 0:
            continue
        med = np.median(r[m])
        # bootstrap (by point) error on the median, cheap
        rng = np.random.default_rng(1)
        bs = [np.median(rng.choice(r[m], m.sum())) for _ in range(300)]
        out.append((lo, hi, m.sum(), med, np.std(bs), np.mean(r[m])))
    return out


results = {}
lines = []
for name in MODELS:
    r = fit(name)
    err, C = hessian_err(name, r.x)
    k = MODELS[name]
    a, eta, sig = unpack(name, r.x)
    results[name] = dict(p=r.x, lnL=-r.fun, AIC=2 * k + 2 * r.fun, err=err)
    print(f"\n[{name}] max lnL = {-r.fun:.3f}  AIC = {2*k + 2*r.fun:.3f}  (k={k})")
    print(f"   a = {a:.4e} m/s^2  (log10 a = {r.x[0]:.4f} +- {err[0]:.4f} Hessian)"
          f"  -> a = ({a*1e10:.4f} +- {a*1e10*np.log(10)*err[0]:.4f}) e-10")
    if name == "H2":
        print(f"   eta = {eta:.4f} +- {eta*np.log(10)*err[2]:.4f} (Hessian)")
        print(f"   corr(log a, log eta) = {C[0,2]/np.sqrt(C[0,0]*C[2,2]):.3f}")
    print(f"   sigma_int = {sig:.4f} dex (+- {sig*np.log(10)*err[1]:.4f})")
    print("   binned residuals (log g_bar bin, N, median, err(median), mean):")
    for lo, hi, n, med, e, mean in binned_resid(name, r.x):
        print(f"     [{lo:6.2f},{hi:6.2f})  N={n:4d}  med={med:+.4f} +- {e:.4f}  mean={mean:+.4f}")

best = max(v["lnL"] for v in results.values())
print("\nSummary mode A")
print(" model    lnL       dlnL(best)   AIC       dAIC")
amin = min(v["AIC"] for v in results.values())
for n, v in results.items():
    print(f"  {n:3s}  {v['lnL']:10.3f}  {v['lnL']-best:+8.3f}  {v['AIC']:10.3f}  {v['AIC']-amin:+8.3f}")
lr = 2 * (results["H2"]["lnL"] - results["H1"]["lnL"])
print(f"\nLikelihood ratio 2*dlnL(H2-H1) = {lr:.3f}")

# --- bootstrap over galaxies -----------------------------------------------
NB = 200
rng = np.random.default_rng(12345)
ug = np.unique(gal)
pts = {g: np.where(gal == g)[0] for g in ug}
boot = {n: [] for n in MODELS}
for b in range(NB):
    sel = rng.choice(ug, len(ug), replace=True)
    idx = np.concatenate([pts[g] for g in sel])
    for name in MODELS:
        r = fit(name, idx=idx, p0=results[name]["p"])
        boot[name].append(r.x)
print(f"\nGalaxy bootstrap ({NB} resamples): 16-50-84 percentiles")
for name in MODELS:
    B = np.array(boot[name])
    a = 10 ** B[:, 0] * 1e10
    q = np.percentile(a, [16, 50, 84])
    print(f"  {name}: a/1e-10 = {q[1]:.4f} (+{q[2]-q[1]:.4f} / -{q[1]-q[0]:.4f}), "
          f"std = {a.std():.4f}")
    s = 10 ** B[:, 1]
    print(f"       sigma_int std = {s.std():.4f}")
    if name == "H2":
        e = 10 ** B[:, 2]
        q = np.percentile(e, [16, 50, 84])
        print(f"       eta = {q[1]:.4f} (+{q[2]-q[1]:.4f} / -{q[1]-q[0]:.4f}), std = {e.std():.4f}")
    if name == "H2":
        pass
# bootstrap of the H2-H1 likelihood ratio is not meaningful per resample; skip

# --- sensitivity of a0 (model M) to a global rescaling of Y -----------------
print("\nSensitivity of fitted scale to global Y rescaling (Y_d, Y_b) x f:")
for f in (0.8, 1.0, 1.2):
    gbf = gbar(D, 0.5 * f, 0.7 * f)
    kk = gbf > 0
    x, y, s = np.log10(gbf[kk]), D["lgobs"][kk], D["sig_obs"][kk]
    for name in ("M", "H1"):
        def nl(p):
            r = y - model_log_gobs(name, x, 10 ** p[0])
            v = s * s + 10 ** (2 * p[1])
            return 0.5 * np.sum(r * r / v + np.log(2 * np.pi * v))
        r = minimize(nl, results[name]["p"][:2], method="Nelder-Mead",
                     options=dict(xatol=1e-7, fatol=1e-9))
        print(f"  f={f:.1f}  {name}: a = {10**r.x[0]*1e10:.4f}e-10, sigma_int={10**r.x[1]:.4f}, lnL={-r.fun:.2f}")

np.save("fitA_params.npy", {n: v["p"] for n, v in results.items()}, allow_pickle=True)
print(f"\nelapsed {time.time()-t0:.1f} s")
