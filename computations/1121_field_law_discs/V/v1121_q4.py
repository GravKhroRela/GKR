"""1121 V -- Q4: does the SPARC residual to the local law correlate with the predicted field-law offset?
r_obs = log10 g_obs - log10 g_loc(g_bar),  Delta = calibrated sheet formula (Q2), y = 2piG Sigma_disc/g_bar.
Uncertainties: galaxy bootstrap (points within a galaxy are not independent)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1121/V")
import numpy as np, pickle, os
from v1121_core import *
from v1121_data import load
P_CAL = np.load("/home/claude/gkr/dossier_1121/V/calib_params.npy")
def delta_cal(gb, Sig, rho, cscale=1.0):
    ds = delta_sheet(gb, Sig)
    c = np.clip(P_CAL[0] + P_CAL[1] * rho, 0.3, 1.0) * cscale
    return c * ds + P_CAL[2] * (1 - np.exp(-(rho / 3.5) ** 3))

PK = "/home/claude/gkr/dossier_1121/V/gals.pkl"
if os.path.exists(PK): gals = pickle.load(open(PK, "rb"))
else:
    gals = load(); pickle.dump(gals, open(PK, "wb"))

def build(Ud=0.5, Ub=0.7, gas="A", gasfac=1.0, bul_sheet=False, cscale=1.0, ecut=0.1, emode="obs"):
    cols = {k: [] for k in ("gal", "R", "rho", "x", "y", "r", "D", "TU", "theta", "hasB", "inner", "Dist", "Inc", "eV", "Vo", "gb", "fbul")}
    for gi, g in enumerate(gals):
        R = g["R"]
        Vb2 = Ud * g["Vd"] * np.abs(g["Vd"]) + Ub * g["Vb"] ** 2 + g["Vg"] * np.abs(g["Vg"])
        gb = Vb2 / R
        gobs = g["Vo"] ** 2 / R
        Sg = (g["SgA"] if gas == "A" else g["SgB"]) * gasfac
        Sig = Ud * g["SBd"] + Sg + (Ub * g["SBb"] if bul_sheet else 0)
        ok = (gb > 0) & (g["Vo"] > 0) & (R > 0)
        Vref = g["Vo"] if emode == "obs" else np.sqrt(np.maximum(law(np.maximum(gb, 1e-30)) * R, 1e-9))
        if ecut is not None: ok &= g["eV"] / np.maximum(Vref, 1e-9) < ecut
        if ok.sum() < 3: continue
        gbk = gb[ok]
        r = np.log10(gobs[ok] / law(gbk))
        rho = R[ok] / g["Rd"]
        Dp = delta_cal(gbk, Sig[ok], rho, cscale)
        # Upsilon_d template: d r_loc / d log10 Ud = -(dlog g_loc/dlog g_b) * f_disc
        eps = 1e-3
        s = (np.log10(law(gbk * 10 ** eps)) - np.log10(law(gbk))) / eps
        fd = Ud * g["Vd"][ok] * np.abs(g["Vd"][ok]) / Vb2[ok]
        cols["gal"].append(np.full(ok.sum(), gi)); cols["R"].append(R[ok]); cols["rho"].append(rho)
        cols["x"].append(gbk / A0); cols["y"].append(2 * np.pi * G * Sig[ok] * PC2 / gbk)
        cols["r"].append(r); cols["D"].append(Dp); cols["TU"].append(-s * fd)
        cols["theta"].append(206.265 * R[ok] / g["D"]); cols["hasB"].append(np.full(ok.sum(), g["hasB"]))
        cols["inner"].append(rho < 2); cols["Dist"].append(np.full(ok.sum(), g["D"])); cols["Inc"].append(np.full(ok.sum(), g["Inc"]))
        cols["eV"].append(g["eV"][ok]); cols["Vo"].append(g["Vo"][ok]); cols["gb"].append(gbk)
        cols["fbul"].append(Ub * g["Vb"][ok] ** 2 / Vb2[ok])
    return {k: np.concatenate(v) for k, v in cols.items()}

RNG = np.random.default_rng(1121)
NB = 1000
def boot_weights(gal, nb=NB):
    ug = np.unique(gal); idx = np.searchsorted(ug, gal)
    W = np.empty((nb, len(gal)))
    for b in range(nb):
        cnt = np.bincount(RNG.integers(0, len(ug), len(ug)), minlength=len(ug))
        W[b] = cnt[idx]
    return W

def fe_slope(r, d, grp, w):
    """weighted slope of r on d with group fixed effects (grp integer labels)."""
    sw = np.bincount(grp, w); sw[sw == 0] = 1
    rm = np.bincount(grp, w * r) / sw; dm = np.bincount(grp, w * d) / sw
    dr = r - rm[grp]; dd = d - dm[grp]
    return np.sum(w * dr * dd) / np.sum(w * dd * dd)

def xbins(x, width=0.25):
    return np.floor(np.log10(x) / width).astype(int) - np.floor(np.log10(x) / width).astype(int).min()

def test_slope(T, sel=None, grp="x", cov=None, label=""):
    k = np.ones(len(T["r"]), bool) if sel is None else sel
    r, d, gal = T["r"][k], T["D"][k], T["gal"][k]
    g = xbins(T["x"][k]) if grp == "x" else np.unique(gal, return_inverse=True)[1]
    if cov is not None:                    # partial out a covariate within groups (Frisch-Waugh)
        c = cov[k]
        bc = lambda v, w: v - fe_slope(v, c, g, w) * c
    W = boot_weights(gal)
    def one(w):
        rr, dd = r, d
        if cov is not None: rr, dd = bc(r, w), bc(d, w)
        return fe_slope(rr, dd, g, w)
    s0 = one(np.ones(len(r)))
    sb = np.array([one(w) for w in W])
    se = sb.std()
    return s0, se, k.sum(), len(np.unique(gal))

def test_spearman(T, sel=None, var="D"):
    """within-x-bin Spearman of r vs var, pooled (rank-transform within bins, then Pearson), galaxy bootstrap."""
    from scipy.stats import rankdata
    k = np.ones(len(T["r"]), bool) if sel is None else sel
    r, v, gal = T["r"][k], T[var][k] if isinstance(var, str) else var[k], T["gal"][k]
    g = xbins(T["x"][k])
    rr = np.empty_like(r); vv = np.empty_like(v)
    for b in np.unique(g):
        m = g == b
        rr[m] = (rankdata(r[m]) - 0.5) / m.sum() - 0.5; vv[m] = (rankdata(v[m]) - 0.5) / m.sum() - 0.5
    W = boot_weights(gal, 400)
    f = lambda w: np.sum(w * rr * vv) / np.sqrt(np.sum(w * rr * rr) * np.sum(w * vv * vv))
    return f(np.ones(len(r))), np.array([f(w) for w in W]).std()

def inner_outer(T, sel=None):
    k = np.ones(len(T["r"]), bool) if sel is None else sel
    do, dp = [], []
    for gi in np.unique(T["gal"][k]):
        m = k & (T["gal"] == gi)
        a = m & T["inner"]; b = m & ~T["inner"]
        if a.sum() >= 2 and b.sum() >= 2:
            do.append(T["r"][a].mean() - T["r"][b].mean()); dp.append(T["D"][a].mean() - T["D"][b].mean())
    do, dp = np.array(do), np.array(dp)
    n = len(do)
    sl = np.polyfit(dp, do, 1)[0] if n > 5 else np.nan
    # bootstrap slope
    bs = []
    for _ in range(1000):
        i = RNG.integers(0, n, n); bs.append(np.polyfit(dp[i], do[i], 1)[0])
    return n, do.mean(), do.std() / np.sqrt(n), np.median(do), dp.mean(), sl, np.std(bs), np.corrcoef(dp, do)[0, 1]

if __name__ == "__main__":
    out = []
    def P(s=""): print(s, flush=True); out.append(s)
    def report(T, lab, sel=None, full=True):
        s, se, n, ng = test_slope(T, sel)
        sp, spe = test_spearman(T, sel)
        line = f"  {lab:46s} Ngal={ng:3d} Npt={n:4d} | x-bin FE slope r~Delta {s:+.2f}+-{se:.2f} (z={s/se:+.1f}) | within-bin Spearman {sp:+.3f}+-{spe:.3f} (z={sp/spe:+.1f})"
        if full:
            s2, se2, _, _ = test_slope(T, sel, grp="gal")
            line += f" | galaxy-FE slope {s2:+.2f}+-{se2:.2f}"
        P(line)
        return s, se
    T0 = build()
    P(f"SPARC Q<=2, Inc>=30, errV/V<0.1, g_bar>0: {len(np.unique(T0['gal']))} galaxies, {len(T0['r'])} points")
    P(f"Delta_pred: median {np.median(T0['D']):+.3f}, 5-95% {np.percentile(T0['D'],5):+.3f}..{np.percentile(T0['D'],95):+.3f}; y median {np.median(T0['y']):.2f}")
    P(f"r_obs: mean {T0['r'].mean():+.3f}, rms {T0['r'].std():.3f}; r_obs - Delta rms {(T0['r']-T0['D']).std():.3f}")

    P("\n[T1/T2] correlation and slope of r_obs vs Delta_pred at fixed x (bins 0.25 dex in g_bar/a0)")
    P("  -- Upsilon / gas / calibration variants")
    for Ud in (0.4, 0.5, 0.6):
        for Ub in (0.5, 0.7):
            report(build(Ud, Ub), f"Ud={Ud} Ub={Ub} gas A")
    report(build(gas="B"), "Ud=0.5 Ub=0.7 gas B (1.33 HI expo, no hole)")
    report(build(gasfac=0.0), "Ud=0.5 Ub=0.7 gas x0 (Sigma_gas=0 in sheet)")
    report(build(gasfac=1.5), "gas A x1.5")
    report(build(bul_sheet=True), "bulge counted in the sheet")
    report(build(cscale=1.17), "calibration h=0.05Rd (x1.17)")
    report(build(cscale=0.74), "calibration h=0.2Rd (x0.74)")
    report(build(ecut=None), "all points (no errV cut)")
    P("  -- with log(1+y^2) instead of Delta (Spearman only, fixed x)")
    sp, spe = test_spearman(T0, var=-np.log10(1 + T0["y"] ** 2)); P(f"  Spearman r vs -log(1+y^2) within x-bins: {sp:+.3f}+-{spe:.3f} (z={sp/spe:+.1f})")

    P("\n[T4] bulge / no bulge (Ud=0.5, Ub=0.7)")
    report(T0, "no bulge", T0["hasB"] == 0)
    report(T0, "with bulge", T0["hasB"] == 1)
    report(T0, "with bulge, points with f_bul<0.1", (T0["hasB"] == 1) & (T0["fbul"] < 0.1))
    for Ub in (0.5,):
        Tb = build(0.5, Ub); report(Tb, f"with bulge Ub={Ub}", Tb["hasB"] == 1)

    P("\n[T3] inner (R<2Rd) - outer per galaxy: obs vs pred")
    for lab, T, sel in (("all Ud=0.5", T0, None), ("no bulge", T0, T0["hasB"] == 0), ("with bulge", T0, T0["hasB"] == 1),
                        ("all Ud=0.4", build(0.4), None), ("all Ud=0.6", build(0.6), None)):
        n, mo, eo, medo, mp, sl, esl, cr = inner_outer(T, sel)
        P(f"  {lab:12s} N={n:3d}: obs mean {mo:+.3f}+-{eo:.3f} (median {medo:+.3f}) ; pred mean {mp:+.3f} ; across-galaxy slope obs~pred {sl:+.2f}+-{esl:.2f}, r={cr:+.2f}")

    P("\n[BS] beam smearing / resolution controls (Ud=0.5): theta = R/D in arcsec")
    report(T0, "theta > 30\"", T0["theta"] > 30)
    report(T0, "theta > 60\"", T0["theta"] > 60)
    report(T0, "theta > 120\"", T0["theta"] > 120)
    report(T0, "D < 10 Mpc", T0["Dist"] < 10)
    report(T0, "D > 20 Mpc", T0["Dist"] > 20)
    report(T0, "R > 0.5 Rd (drop centres)", T0["rho"] > 0.5)
    report(T0, "R > 1 Rd", T0["rho"] > 1)
    report(T0, "Inc 40-80", (T0["Inc"] >= 40) & (T0["Inc"] <= 80))
    s, se, n, ng = test_slope(T0, cov=np.log10(T0["theta"])); P(f"  slope with log(theta) partialled out (x-bin FE): {s:+.2f}+-{se:.2f}")
    s, se, n, ng = test_slope(T0, cov=np.log10(T0["rho"])); P(f"  slope with log(R/Rd) partialled out (x-bin FE): {s:+.2f}+-{se:.2f}")
    # does residual depend on theta at fixed Delta?  slope of r on log theta with Delta partialled
    TT = dict(T0); TT["D"] = np.log10(T0["theta"])
    s, se, n, ng = test_slope(TT, cov=T0["D"]); P(f"  slope r ~ log(theta) at fixed x with Delta partialled: {s:+.3f}+-{se:.3f} dex/dex")
    s, se, n, ng = test_slope(TT); P(f"  slope r ~ log(theta) at fixed x (no Delta): {s:+.3f}+-{se:.3f}")
    # resolution relative to Delta: within small-theta and large-theta halves, at matched Delta
    med = np.median(T0["theta"])
    for lab, sel in (("theta<median", T0["theta"] < med), ("theta>median", T0["theta"] >= med)):
        report(T0, lab, sel, full=False)

    P("\n[UPS] degeneracy with Upsilon_d (template T_U = d r_loc/d log Ud)")
    P(f"  corr(Delta, T_U) all points {np.corrcoef(T0['D'], T0['TU'])[0,1]:+.2f} ; within galaxies (demeaned) "
      f"{np.corrcoef(T0['D']-np.bincount(T0['gal'],T0['D'])[T0['gal']]/np.bincount(T0['gal'])[T0['gal']], T0['TU']-np.bincount(T0['gal'],T0['TU'])[T0['gal']]/np.bincount(T0['gal'])[T0['gal']])[0,1]:+.2f}")
    # per-galaxy free Upsilon (linearised): residualise r and Delta on [1, T_U] in each galaxy, then pooled slope
    rr = np.empty_like(T0["r"]); dd = np.empty_like(T0["D"])
    for gi in np.unique(T0["gal"]):
        m = T0["gal"] == gi
        X = np.vstack([np.ones(m.sum()), T0["TU"][m]]).T
        if m.sum() > 3 and np.ptp(T0["TU"][m]) > 1e-3:
            rr[m] = T0["r"][m] - X @ np.linalg.lstsq(X, T0["r"][m], rcond=None)[0]
            dd[m] = T0["D"][m] - X @ np.linalg.lstsq(X, T0["D"][m], rcond=None)[0]
        else:
            rr[m] = T0["r"][m] - T0["r"][m].mean(); dd[m] = T0["D"][m] - T0["D"][m].mean()
    W = boot_weights(T0["gal"])
    f = lambda w: np.sum(w * rr * dd) / np.sum(w * dd * dd)
    sb = np.array([f(w) for w in W]); P(f"  slope after per-galaxy offset + free Upsilon_d template: {f(np.ones(len(rr))):+.2f}+-{sb.std():.2f}")
    P(f"  remaining Delta variance after the Upsilon template: {np.var(dd)/np.var(T0['D']-np.bincount(T0['gal'],T0['D'])[T0['gal']]/np.bincount(T0['gal'])[T0['gal']]):.2f} of within-galaxy variance")
    # variance budget of r_obs
    gm = np.bincount(T0["gal"], T0["r"])[T0["gal"]] / np.bincount(T0["gal"])[T0["gal"]]
    P(f"  variance budget of r_obs (dex^2): total {np.var(T0['r']):.4f}; galaxy offsets {np.var(gm):.4f}; "
      f"within-galaxy {np.var(T0['r']-gm):.4f}; within after free Upsilon template {np.var(rr):.4f}")
    P(f"  share of within-galaxy variance removed by Upsilon_d template: {1-np.var(rr)/np.var(T0['r']-gm):.2f}; "
      f"by Delta (slope 1, after offsets): {1-np.var(T0['r']-gm-(T0['D']-np.bincount(T0['gal'],T0['D'])[T0['gal']]/np.bincount(T0['gal'])[T0['gal']]))/np.var(T0['r']-gm):+.2f}")
    pickle.dump(T0, open("/home/claude/gkr/dossier_1121/V/T0.pkl", "wb"))
    open("/home/claude/gkr/dossier_1121/V/out_q4.txt", "w").write("\n".join(out) + "\n")
