"""Q3: dependence on the normalisation (point mass): V_c/V_law at fixed radii
over the window where the 300-500 kpc plateau is within 5 % of the law."""
import numpy as np
from core import Baryons, solve_hydro
from q3_scan import analyse
bar = Baryons("point", 6e10).tabulate()
print(" lnPt0   Mc(r_b)/law  [300,500]max  Vc/Vlaw at r = 10, 20, 30, 50, 100 kpc")
for lp in np.arange(17.5, 21.51, 0.25):
    s = solve_hydro(bar, np.exp(lp))
    o = analyse(bar, s, "")[0]
    v = [np.interp(r, s["r"], s["Vc"]) / float(bar.V_law(r)) for r in [10, 20, 30, 50, 100]]
    flag = "*" if o["out300"] < 0.05 else " "
    print(f" {lp:6.2f}{flag} {o['Mc_rb']:8.3f}   {o['out300']:.4f}    " + "  ".join(f"{x:.3f}" for x in v))
print("(* : plateau 300-500 kpc within 5 % of the law)")
