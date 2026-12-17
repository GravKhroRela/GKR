"""Q1: derive accelerations from eps as a_s = -d eps / d f_s (f_s = partial field of species s),
with X re-minimised inside the phase (envelope), and compare to the protocol formulas.
Also test alternative hypotheses for statement B11."""
import numpy as np
from core import *

rng = np.random.default_rng(1197)

def a_num(epsfun, b, h, d=1e-6):
    gb = -(epsfun(b + d, h) - epsfun(b - d, h)) / (2 * d)
    gh = -(epsfun(b, h + d) - epsfun(b, h - d)) / (2 * d)
    return gb, gh

# Newtonian sanity: eps_N = -1/2 (b+h)^2 -> both species get b+h
out = []
N = 4000
logb = rng.uniform(-4, 1.5, N)
b_s = 10**logb
h_s = rng.uniform(0.0005, 0.999, N)
maxerr = {"open_bar": 0, "open_mob": 0, "closed_bar": 0, "closed_mob": 0}
n_hp = n_hlp = 0
eq_hp = 0
for b, h in zip(b_s, h_s):
    p = float(pstar(b)[0])
    if abs(h - p) < 1e-4:  # skip kink
        continue
    gb_o, gh_o = a_num(lambda bb, hh: float(eps_open(bb, hh)[0]), b, h)
    gb_c, gh_c = a_num(lambda bb, hh: float(eps_closed(bb, hh)), b, h)
    fb_o, fm_o = acc_open(np.array([b]), np.array([h]))
    fb_c, fm_c = acc_closed(b, h)
    maxerr["open_bar"] = max(maxerr["open_bar"], abs(gb_o - fb_o[0]) / fb_o[0])
    maxerr["open_mob"] = max(maxerr["open_mob"], abs(gh_o - fm_o[0]) / fm_o[0])
    maxerr["closed_bar"] = max(maxerr["closed_bar"], abs(gb_c - fb_c) / fb_c)
    maxerr["closed_mob"] = max(maxerr["closed_mob"], abs(gh_c - fm_c) / fm_c)
    if h >= p:
        n_hp += 1
        if abs(fb_o[0] - fb_c) < 1e-12 * fb_c and abs(fm_o[0] - fm_c) < 1e-9 * fm_c:
            eq_hp += 1
    else:
        n_hlp += 1
print("max rel. error numeric derivative vs protocol formulas:", {k: f"{v_:.1e}" for k, v_ in maxerr.items()})
print(f"h>=p points: {n_hp}, open==closed accelerations in {eq_hp}")

# gain: Bregman form, positive whatever the sign of p-h (unconstrained)
G_unc = b_s * (pstar(b_s) - h_s) - (v(pstar(b_s)) - v(h_s))
print("unconstrained gain b(p-h)-[v(p)-v(h)] min over all points (h<1):", G_unc.min())
sel = h_s > pstar(b_s)
print("  min over h>p points:", G_unc[sel].min(), " (>0: an unconstrained gain would open p<h<1)")

# ratios in region p<h<1 under three hypotheses
print("\nExamples in region p<h<1 (b, h, p): ratio g_mob/g_bar under")
print("  (R) reduction X=max(h,p)      (U) unconstrained X=p      (B11) g_bar=b+h, g_mob=h+v'(h)")
for b, h in [(0.01, 0.3), (0.1, 0.5), (0.05, 0.25), (1.0, 0.9), (0.3, 0.7)]:
    p = float(pstar(b)[0])
    R = (h + min(float(vp(h)), b)) / (b + max(h, p))
    U = (h + float(vp(h))) / (b + p)
    B = (h + float(vp(h))) / (b + h)
    # check U by numerical derivative of eps(b,h,X=p(b))
    eU = lambda bb, hh: float(eps(bb, hh, pstar(bb)[0]))
    gbU, ghU = a_num(eU, b, h)
    print(f"  b={b:5.2f} h={h:4.2f} p={p:.4f}:  R={R:.4f}  U={U:.4f} (num {ghU/gbU:.4f})  B11={B:.4f}")

print("\nExamples in region h<p (open): g_mob/g_bar = (h+v'(h))/(b+p)")
for b, h in [(0.01, 0.01), (0.01, 0.05), (0.1, 0.1), (0.1, 0.25), (1.0, 0.3)]:
    p = float(pstar(b)[0])
    gb, gm = acc_open(np.array([b]), np.array([h]))
    print(f"  b={b:5.2f} h={h:4.2f} p={p:.4f}: g_bar={gb[0]:.4f} g_mob={gm[0]:.4f} ratio={gm[0]/gb[0]:.4f};"
          f" closed b+h={b+h:.4f}; gain={float(gain_open(np.array([b]),np.array([h]))[0]):.3e}")
