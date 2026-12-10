"""1121 V -- Q4 with a selection that does not depend on V_obs: errV / V_loc(model) < cut.
(The cut errV/V_obs < 0.1 preferentially removes points that scattered low: a bias against the signal.)"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1121/V")
from v1121_q4 import *
out = []
def P(s=""): print(s, flush=True); out.append(s)
def rep(T, lab, sel=None):
    s, se, n, ng = test_slope(T, sel); sp, spe = test_spearman(T, sel); s2, se2, _, _ = test_slope(T, sel, grp="gal")
    P(f"  {lab:40s} Ngal={ng:3d} Npt={n:4d} | x-bin FE slope {s:+.2f}+-{se:.2f} (z={s/se:+.1f}) | Spearman {sp:+.3f}+-{spe:.3f} (z={sp/spe:+.1f}) | galaxy-FE {s2:+.2f}+-{se2:.2f}")
    return s, se
for cut in (0.1, 0.2):
    P(f"\n== cut errV/V_loc < {cut}")
    for Ud in (0.4, 0.5, 0.6):
        for Ub in (0.5, 0.7):
            rep(build(Ud, Ub, ecut=cut, emode="model"), f"Ud={Ud} Ub={Ub}")
    T = build(ecut=cut, emode="model")
    P(f"  [Ud=0.5,Ub=0.7] {len(np.unique(T['gal']))} galaxies, {len(T['r'])} points")
    rep(build(gas="B", ecut=cut, emode="model"), "gas B")
    rep(build(gasfac=0, ecut=cut, emode="model"), "gas x0")
    rep(build(cscale=1.17, ecut=cut, emode="model"), "calib h=0.05")
    rep(build(cscale=0.74, ecut=cut, emode="model"), "calib h=0.2")
    rep(T, "no bulge", T["hasB"] == 0); rep(T, "with bulge", T["hasB"] == 1)
    rep(T, "theta>30\"", T["theta"] > 30); rep(T, "theta>60\"", T["theta"] > 60); rep(T, "theta>120\"", T["theta"] > 120)
    rep(T, "D<10 Mpc", T["Dist"] < 10); rep(T, "D>=10 Mpc", T["Dist"] >= 10)
    rep(T, "R>0.5 Rd", T["rho"] > 0.5); rep(T, "R>1 Rd", T["rho"] > 1)
    med = np.median(T["theta"]); rep(T, "theta<median", T["theta"] < med); rep(T, "theta>=median", T["theta"] >= med)
    s, se, _, _ = test_slope(T, cov=np.log10(T["theta"])); P(f"  slope with log(theta) partialled: {s:+.2f}+-{se:.2f}")
    TT = dict(T); TT["D"] = np.log10(T["theta"]); s, se, _, _ = test_slope(TT, cov=T["D"])
    P(f"  slope r~log(theta) at fixed x, Delta partialled: {s:+.3f}+-{se:.3f}")
    for lab, sel in (("all", None), ("no bulge", T["hasB"] == 0), ("with bulge", T["hasB"] == 1), ("D<10", T["Dist"] < 10)):
        n, mo, eo, medo, mp, sl, esl, cr = inner_outer(T, sel)
        P(f"  inner-outer {lab:9s} N={n:3d}: obs {mo:+.3f}+-{eo:.3f} (median {medo:+.3f}); pred {mp:+.3f}; slope obs~pred {sl:+.2f}+-{esl:.2f}")
    # Upsilon-free template
    rr = np.empty_like(T["r"]); dd = np.empty_like(T["D"])
    for gi in np.unique(T["gal"]):
        m = T["gal"] == gi
        X = np.vstack([np.ones(m.sum()), T["TU"][m]]).T
        if m.sum() > 3 and np.ptp(T["TU"][m]) > 1e-3:
            rr[m] = T["r"][m] - X @ np.linalg.lstsq(X, T["r"][m], rcond=None)[0]; dd[m] = T["D"][m] - X @ np.linalg.lstsq(X, T["D"][m], rcond=None)[0]
        else:
            rr[m] = T["r"][m] - T["r"][m].mean(); dd[m] = T["D"][m] - T["D"][m].mean()
    W = boot_weights(T["gal"]); f = lambda w: np.sum(w * rr * dd) / np.sum(w * dd * dd)
    P(f"  slope after per-galaxy offset + free Upsilon_d template: {f(np.ones(len(rr))):+.2f}+-{np.array([f(w) for w in W]).std():.2f}")
open("/home/claude/gkr/dossier_1121/V/out_q4c.txt", "w").write("\n".join(out) + "\n")
