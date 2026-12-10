"""1121 V -- which points flip the sign between the two cuts?"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1121/V")
from v1121_q4 import *
out = []
def P(s=""): print(s, flush=True); out.append(s)
Ta = build(ecut=None)
a = Ta["eV"] / Ta["Vo"] < 0.1
Vl = np.sqrt(law(Ta["gb"]) * Ta["R"]); b = Ta["eV"] / Vl < 0.1
for lab, m in (("in model-cut only", b & ~a), ("in obs-cut only", a & ~b), ("in both", a & b)):
    P(f"{lab:18s}: {m.sum():4d} pts, {len(np.unique(Ta['gal'][m])):3d} gal; mean r {Ta['r'][m].mean():+.3f}, mean Delta {Ta['D'][m].mean():+.3f}, median R/Rd {np.median(Ta['rho'][m]):.2f}, median theta {np.median(Ta['theta'][m]):.0f}\", frac no-bulge {np.mean(Ta['hasB'][m]==0):.2f}")
s, se, n, ng = test_slope(Ta, a & b); P(f"slope on points common to both cuts: {s:+.2f}+-{se:.2f} (N={n})")
open("/home/claude/gkr/dossier_1121/V/out_q4f.txt", "w").write("\n".join(out) + "\n")
P("\ncommon-points sample (errV/V_obs<0.1 AND errV/V_loc<0.1), Upsilon variants and free-Upsilon template")
for Ud in (0.4, 0.5, 0.6):
    for Ub in (0.5, 0.7):
        T = build(Ud, Ub, ecut=None)
        Vl = np.sqrt(law(T["gb"]) * T["R"]); m = (T["eV"] / T["Vo"] < 0.1) & (T["eV"] / Vl < 0.1)
        s, se, n, ng = test_slope(T, m); sp, spe = test_spearman(T, m); s2, se2, _, _ = test_slope(T, m, grp="gal")
        # free Upsilon template
        gal = T["gal"][m]; r = T["r"][m]; D = T["D"][m]; TU = T["TU"][m]
        rr = np.empty_like(r); dd = np.empty_like(D)
        for gi in np.unique(gal):
            k = gal == gi
            if k.sum() > 3 and np.ptp(TU[k]) > 1e-3:
                X = np.vstack([np.ones(k.sum()), TU[k]]).T
                rr[k] = r[k] - X @ np.linalg.lstsq(X, r[k], rcond=None)[0]; dd[k] = D[k] - X @ np.linalg.lstsq(X, D[k], rcond=None)[0]
            else: rr[k] = r[k] - r[k].mean(); dd[k] = D[k] - D[k].mean()
        W = boot_weights(gal); f = lambda w: np.sum(w * rr * dd) / np.sum(w * dd * dd)
        P(f"  Ud={Ud} Ub={Ub}: N={n} | x-bin FE slope {s:+.2f}+-{se:.2f} | Spearman {sp:+.3f}+-{spe:.3f} | galaxy-FE {s2:+.2f}+-{se2:.2f} | free-Upsilon {f(np.ones(len(rr))):+.2f}+-{np.array([f(w) for w in W]).std():.2f}")
T = build(ecut=None); Vl = np.sqrt(law(T["gb"]) * T["R"]); m = (T["eV"] / T["Vo"] < 0.1) & (T["eV"] / Vl < 0.1)
for lab, sel in (("no bulge", m & (T["hasB"] == 0)), ("bulge", m & (T["hasB"] == 1)), ("D<10", m & (T["Dist"] < 10)), ("theta>60", m & (T["theta"] > 60))):
    s, se, n, ng = test_slope(T, sel); P(f"  {lab:9s}: slope {s:+.2f}+-{se:.2f} (N={n}, {ng} gal)")
open("/home/claude/gkr/dossier_1121/V/out_q4f.txt", "w").write("\n".join(out) + "\n")
