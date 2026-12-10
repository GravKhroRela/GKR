"""1121 V -- Q4 supplement: where does the positive slope of the uncut sample come from? (beam-smearing control)"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1121/V")
from v1121_q4 import *
out = []
def P(s=""): print(s, flush=True); out.append(s)
Ta = build(ecut=None)
bad = Ta["eV"] / Ta["Vo"] >= 0.1
P(f"uncut sample: {len(Ta['r'])} points; points with errV/V>=0.1: {bad.sum()} in {len(np.unique(Ta['gal'][bad]))} galaxies")
P(f"  those points: median R/Rd {np.median(Ta['rho'][bad]):.2f} (others {np.median(Ta['rho'][~bad]):.2f}); median theta {np.median(Ta['theta'][bad]):.0f}\" (others {np.median(Ta['theta'][~bad]):.0f}\")")
P(f"  mean r_obs {Ta['r'][bad].mean():+.3f} (others {Ta['r'][~bad].mean():+.3f}); mean Delta {Ta['D'][bad].mean():+.3f} (others {Ta['D'][~bad].mean():+.3f})")
for lab, sel in (("uncut, theta>30\"", Ta["theta"] > 30), ("uncut, theta>60\"", Ta["theta"] > 60),
                 ("uncut, D<10 Mpc", Ta["Dist"] < 10), ("uncut, R>0.5Rd", Ta["rho"] > 0.5),
                 ("uncut, errV/V>=0.1 only", bad), ("uncut, no bulge", Ta["hasB"] == 0)):
    s, se, n, ng = test_slope(Ta, sel); sp, spe = test_spearman(Ta, sel)
    P(f"  {lab:28s} Ngal={ng:3d} Npt={n:4d} slope {s:+.2f}+-{se:.2f} (z={s/se:+.1f}); Spearman {sp:+.3f}+-{spe:.3f}")
# error-weighted variant (intrinsic floor 0.08 dex): w = 1/(sig_r^2+0.08^2)
from v1121_q4 import fe_slope, xbins, boot_weights
sr = 2 * Ta["eV"] / Ta["Vo"] / np.log(10)
w0 = 1 / (sr ** 2 + 0.08 ** 2)
g = xbins(Ta["x"]); W = boot_weights(Ta["gal"])
s0 = fe_slope(Ta["r"], Ta["D"], g, w0); sb = np.array([fe_slope(Ta["r"], Ta["D"], g, w0 * w) for w in W])
P(f"  uncut, error-weighted (floor 0.08 dex): slope {s0:+.2f}+-{sb.std():.2f}")
open("/home/claude/gkr/dossier_1121/V/out_q4b.txt", "w").write("\n".join(out) + "\n")
