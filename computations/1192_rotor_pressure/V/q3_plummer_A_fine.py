"""Robustness: variant A (Theta only) with M_core = 0, fine 1D scan of the
pressure at r_s, and r_s varied (0.01, 0.05, 0.2 kpc)."""
import sys
import numpy as np
from core import Baryons
from q3_plummer import tab, solve_A
from q3_scan import analyse
for a, Mb in [(3.0, 6e10), (2.0, 1e9)]:
    bar = tab(Baryons("plummer", Mb, a))
    for rs in [0.01, 0.05, 0.2]:
        best = (9, None)
        for lp in np.arange(-5, 40, 0.02):
            s = solve_A(bar, lp, 0.0, rs=rs, n=800)
            if not s["ok"]:
                continue
            v = analyse(bar, s, "")[0]["maxall"]
            if v < best[0]:
                best = (v, lp)
        print(f"Plummer a={a} M={Mb:.0e} r_s={rs}: min over lnP of max|dV/V|[1,500] = {best[0]:.4f} (lnP={best[1]:.2f})")
        sys.stdout.flush()
