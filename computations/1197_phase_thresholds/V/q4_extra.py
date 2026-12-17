"""Extra: X-COP MHSE@R200 outliers; Gastaldello groups vs model halo of same M_D at r_D."""
import numpy as np
from scipy.optimize import brentq
from core import *
from halos import Halo
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    from q4_obs import read, hp, DATA

xc = read(DATA + "astro/content/07_clusters_groups_xcop/xcop_eckert19.csv")
for c in xc:
    r = float(c["R200_Mpc"]) * 1000; M = float(c["MHSE200"]) * 1e14
    b, h, p = hp(M, float(c["fgas200"]) * M + 0.015 * M, r)
    if h / p < 1.05: print(f"X-COP MHSE R200, f*=0.015: {c['name']} h/p={h/p:.2f}")

print("\nGastaldello groups vs model halo (inherited charge, protocol models) with the same total NFW mass at r_D")
gr = read(DATA + "web/gastaldello07_table4.csv")
for g in gr:
    r = float(g["r_D_kpc"]); M = float(g["M_D_1e13"]) * 1e13; D = float(g["Delta"])
    Mb = float(g["fgas_D"]) * M + 0.8 * float(g["LK_1e11"]) * 1e11
    b, h, p = hp(M, Mb, r)
    obs = (b + h) / (b + p)
    def f(l):
        H = Halo(10**l); rD = brentq(lambda x: H.M_nfw(x) - D * RHO_CRIT * 4/3*np.pi*x**3, 1e-3*H.R200, 2*H.R200)
        return H.M_nfw(rD) - M
    l = brentq(f, 11, 16); H = Halo(10**l)
    rD = brentq(lambda x: H.M_nfw(x) - D * RHO_CRIT * 4/3*np.pi*x**3, 1e-3*H.R200, 2*H.R200)
    rat, op, bm, hm, pm = H.ratio_pred_law(np.array([rD]))
    print(f"  {g['name']:>11} Delta={D:5.0f} r_D obs {r:4.0f} model {rD:4.0f} kpc | M/M_law obs {obs:.2f}  model {rat[0]:.2f} (model h/p {hm[0]/pm[0]:.2f}, M500 model {H.M500:.2e})")
