"""1121 V -- Q4: Upsilon degeneracy and variance budget, unbiased selection errV/V_loc<0.1; distance/inclination as galaxy offsets."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1121/V")
from v1121_q4 import *
out = []
def P(s=""): print(s, flush=True); out.append(s)
for Ud in (0.4, 0.5, 0.6):
    T = build(Ud, 0.7, ecut=0.1, emode="model")
    gal = T["gal"]; cnt = np.bincount(gal)
    dm = lambda v: v - (np.bincount(gal, v) / np.maximum(cnt, 1))[gal]
    rw, Dw, Uw = dm(T["r"]), dm(T["D"]), dm(T["TU"])
    rr = np.empty_like(rw); dd = np.empty_like(Dw)
    for gi in np.unique(gal):
        m = gal == gi
        if m.sum() > 3 and np.ptp(T["TU"][m]) > 1e-3:
            X = np.vstack([np.ones(m.sum()), T["TU"][m]]).T
            rr[m] = T["r"][m] - X @ np.linalg.lstsq(X, T["r"][m], rcond=None)[0]; dd[m] = T["D"][m] - X @ np.linalg.lstsq(X, T["D"][m], rcond=None)[0]
        else: rr[m] = rw[m]; dd[m] = Dw[m]
    W = boot_weights(gal); f = lambda w: np.sum(w * rr * dd) / np.sum(w * dd * dd)
    P(f"Ud={Ud}: Npt={len(gal)}; corr(Delta,T_U) within galaxies {np.corrcoef(Dw,Uw)[0,1]:+.2f}; Delta variance left after Upsilon template {np.var(dd)/np.var(Dw):.2f}")
    P(f"   var r_obs {np.var(T['r']):.4f} = galaxy offsets {np.var(T['r']-rw):.4f} (Upsilon, D, i, a0 normalisation) + within {np.var(rw):.4f};"
      f" within after free-Upsilon template {np.var(rr):.4f} ({1-np.var(rr)/np.var(rw):.0%} of within removed by Upsilon)")
    P(f"   within-galaxy variance removed by Delta at slope 1: {1-np.var(rw-Dw)/np.var(rw):+.1%}; at best slope: {np.sum(rw*Dw)**2/np.sum(Dw*Dw)/np.sum(rw*rw):.1%}")
    P(f"   slope (galaxy offsets + free Upsilon template): {f(np.ones(len(rr))):+.2f}+-{np.array([f(w) for w in W]).std():.2f}")
open("/home/claude/gkr/dossier_1121/V/out_q4e.txt", "w").write("\n".join(out) + "\n")
