"""1220 / V - Q4: confront the end state of the recoil (all labelled charge in a shell at the area-law radius
R_area = sqrt(G M_c / a0), law inside, Keplerian with M_b + M_c outside) and the 5% bump criterion with SPARC.
M_b = 0.5 L[3.6] + 1.33 M_HI (Lelli+2016 table), quality Q <= 2, inc >= 30 deg. Inventory M_c = M_law(r_ex) for a point mass,
r_ex(M_b) interpolated in log-log on the article's values (107, 137, 180, 254 kpc for 3e9, 3e10, 6e10, 1e11), extrapolated
with the end slopes.  Observed rotation curves: rotmod files.
Also the transient: the wall must stay within the 5%-bump radius (~0.91 r_ex) to pass; time spent there from v3.
"""
import numpy as np, os
from lib1220 import *

D = "/home/claude/depot_gkr/data/sparc"
rows = {}
for line in open(os.path.join(D, "SPARC_Lelli2016c.mrt")):
    p = line.split()
    if len(p) < 18:
        continue
    try:
        T = int(p[1]); L = float(p[7]); MHI = float(p[13]); Q = int(p[17]); inc = float(p[5]); Vflat = float(p[15])
    except ValueError:
        continue
    rows[p[0]] = dict(L=L, MHI=MHI, Q=Q, inc=inc, Vflat=Vflat)
lm = np.log10([3e9, 3e10, 6e10, 1e11]); lr = np.log10([107.0, 137.0, 180.0, 254.0])
def rex_of(Mb):
    x = np.log10(Mb)
    if x < lm[0]: return 10**(lr[0] + (x - lm[0]) * (lr[1] - lr[0]) / (lm[1] - lm[0]))
    if x > lm[-1]: return 10**(lr[-1] + (x - lm[-1]) * (lr[-1] - lr[-2]) / (lm[-1] - lm[-2]))
    return 10**np.interp(x, lm, lr)

res = []
for name, d in rows.items():
    if d["Q"] > 2 or d["inc"] < 30:
        continue
    f = os.path.join(D, "rotmod", f"{name}_rotmod.dat")
    if not os.path.exists(f):
        continue
    a = np.loadtxt(f, comments="#")
    if a.ndim == 1 or len(a) < 3:
        continue
    R, Vo = a[:, 0], a[:, 1]
    Mb = 1e9 * (0.5 * d["L"] + 1.33 * d["MHI"])
    rex = rex_of(Mb)
    Mc = rex**2 * q_law(G * Mb / rex**2) / G
    Ra = np.sqrt(G * Mc / A0)
    Vf = (G * Mb * A0)**0.25
    beyond = R > Ra
    if beyond.any():
        Vp = np.sqrt(G * (Mb + Mc) / R[beyond])
        ratio_last = Vo[beyond][-1] / Vp[-1]
        ratio_first = Vo[beyond][0] / Vp[0]
    else:
        ratio_last = ratio_first = np.nan
    res.append((name, Mb, rex, Ra, R[-1], beyond.sum(), ratio_first, ratio_last, Vf, Vo[-1], R[-1] / rex))
res.sort(key=lambda x: x[1])
n = len(res)
nb = sum(1 for r in res if r[5] > 0)
print(f"SPARC galaxies (Q<=2, inc>=30): {n}; with at least one point beyond R_area: {nb} ({100*nb/n:.0f} %)")
rl = np.array([r[4] / r[3] for r in res])
print(f"R_last / R_area: median {np.median(rl):.2f}, 16-84%: {np.percentile(rl,16):.2f}-{np.percentile(rl,84):.2f}")
print(f"R_last / r_ex : median {np.median([r[10] for r in res]):.3f}, max {max(r[10] for r in res):.3f}; galaxies with R_last > 0.906 r_ex"
      f" (where a 5% bump at the wall could be seen directly): {sum(1 for r in res if r[10] > 0.906)}")
fr = np.array([r[6] for r in res if r[5] > 0]); lr_ = np.array([r[7] for r in res if r[5] > 0])
print(f"observed / end-state prediction, first point beyond R_area: median {np.median(fr):.2f} (16-84%: {np.percentile(fr,16):.2f}-{np.percentile(fr,84):.2f});"
      f" last point: median {np.median(lr_):.2f} ({np.percentile(lr_,16):.2f}-{np.percentile(lr_,84):.2f})")
print(f"fraction beyond R_area where the observed speed is >5% off the end-state Kepler curve at the first point: "
      f"{np.mean(np.abs(fr-1) > 0.05)*100:.0f} %; observed below prediction by >20%: {np.mean(fr < 0.8)*100:.0f} %")
print("\nexamples (name, M_b, r_ex, R_area, R_last, n_beyond, V_obs/V_pred first, last):")
for r in res[::max(1, n // 15)]:
    print(f"  {r[0]:12s} Mb={r[1]:.2e} r_ex={r[2]:5.0f} R_area={r[3]:5.1f} R_last={r[4]:5.1f} n={r[5]:3d}  {r[6]:.2f} {r[7]:.2f}")
