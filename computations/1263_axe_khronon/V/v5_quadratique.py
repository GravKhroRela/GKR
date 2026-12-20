"""V1263 Q2/Q3/Q5: the analytic (convex) form F = (|a|/a_s)^2, i.e. (K_u k c^4/2a_s^2)[a^2 h^{mn} - a^m a^n] d_m u d_n u.
Always elliptic (Hessian in a is positive semi-definite).  Stability threshold with and without lapse response;
size of the lapse back-reaction ratio k F u'^2/(B w_t^2) = k u'^2/(B a_s^2) in the law region."""
import sys; sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings('ignore')
import lib1263 as L6
from lib1263 import *
from scipy.optimize import brentq
L6.FORMS['s2'] = lambda s: s**2
for kp in (0.29, 0.5, 1.0, 2.0):
    out = []
    for sv in (None, 1.0):
        try:
            # stable for small a_s (large weight)
            t = brentq(lambda ws: mineig(block(kp, 's2', ws, s=sv)), 1e-5, 1.0)
        except ValueError:
            t = np.nan
        out.append(t)
    print(f'F=(|a|/a_s)^2, k={kp:4.2f}: stable for a_s < {out[0]:.3e} a0 (axis frozen) ; < {out[1]:.3e} a0 (lapse response)')
r = x * U.Lkpc
for kp, ws in ((1.0, 5e-3), (1.0, 1e-2)):
    print(f'k={kp}, a_s={ws:.0e} a0: min H1 (response) = {mineig(block(kp, "s2", ws, s=1.0)):+.4f} ; '
          f'local k_eff = k (w_t/a_s)^2 and back-reaction k u\'^2/(B a_s^2):')
    for rk in (10, 50, 100, 180, 391, 550, 700):
        i = np.argmin(abs(r - rk))
        print(f'     r={rk:4d} kpc: k_eff = {kp*(wt[idx][i]/ws)**2:.3e} ; back-reaction = {kp*up[idx][i]**2/(Bc*ws**2):.3e}')
