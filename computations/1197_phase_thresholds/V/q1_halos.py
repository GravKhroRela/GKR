"""g_mob/g_bar in real halo regions where the open phase is effective (open & h<p)."""
import numpy as np
from halos import *
print("g_mob/g_bar (open phase formulas) at radii in the effective region, inherited charge")
for M200 in [1e12, 5e12, 1e13, 1e14, 1e15]:
    H = Halo(M200)
    out = []
    for x in [1.0, 1.5, 2.0, 3.0]:
        r = np.array([x * H.R500])
        op, Gq, b, h, p = H.selection(r)
        gb, gm = acc_open(b, h)
        tag = "eff" if (op[0] and h[0] < p[0]) else "h>=p"
        out.append(f"{x:.1f}R500: {gm[0]/gb[0]:.3f} ({tag})")
    print(f"  M200={M200:.0e}: " + "  ".join(out))
