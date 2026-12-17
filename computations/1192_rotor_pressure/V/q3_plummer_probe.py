"""Probe the Plummer family: fine scan of the central pressure."""
import sys
import numpy as np
from core import Baryons, solve_hydro, G
from q3_scan import analyse, law_mass
a = float(sys.argv[1]); lo, hi, n = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
bar = Baryons("plummer", 6e10, a).tabulate()
for lp in np.linspace(lo, hi, n):
    s = solve_hydro(bar, np.exp(lp))
    if not s["ok"]:
        print(f"{lp:8.3f} failed"); continue
    o, rr, dev = analyse(bar, s, "")
    Mc1 = np.interp(1.0, s["r"], s["Mc"]); Mc01 = np.interp(0.1, s["r"], s["Mc"])
    print(f"{lp:8.3f} maxall={o['maxall']:.4f}@{o['r_maxall']:6.1f} tr=[{o['mintr']:+.3f},{o['maxtr_signed']:+.3f}]"
          f" out300={o['out300']:.4f} Mc(0.1)={Mc01:.2e} Mc(1)={Mc1:.2e} Mc(rb)/law={o['Mc_rb']:.3f} Mc(500)={o['Mc_500']:.2e}")
