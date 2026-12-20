"""V1258 - Q2/Q4 complements: (a) gam_c with the GL axis rigidity k_n=2.5 ; (b) analytic saturating form
E = (K_perp/2) |w x grad u|^2/(w^2+ws^2) (no independent axis): threshold ws ; (c) healing lengths ; (d) wave speeds."""
import warnings; warnings.filterwarnings('ignore')
from lib1258 import *
from scipy.optimize import brentq
for kn in (0.0092, 0.5, 2.5):
    g, _, _ = crit(lambda G: mineig(block(1.0, G, kn, mexp=2)), 1e-3, 1e14)
    print(f'(a) kp=1, m=2, k_n={kn}: gam_c = {g:.3e}  (gam_c/B = {g/U.B:.2f})', flush=True)
    if kn == 2.5:
        for ww in (0.007, 0.0):
            xi = np.sqrt(kn / (g * ww**2)) * U.Lkpc if ww > 0 else np.inf
            print(f'    orientation healing length L sqrt(k_n/(gam w^2)) at w={ww}: {xi:.0f} kpc')
gc2, _, _ = crit(lambda G: mineig(block(1.0, G, 0.0, mexp=2)), 1e-3, 1e14)
for rk in (391, 450, 550, 700):
    i = np.argmin(abs(X * U.Lkpc - rk))
    print(f'    self-orientation ratio gam_c w^2 u^2/(k_perp u\'^2) at {rk} kpc: {gc2*w[i]**2*u[i]**2/up[i]**2:.3f}')
# (b) saturating analytic form: weight g_p = w^2/(w^2+ws^2) on k_perp, rigid axis = q^
WEIGHTS['sat'] = None
def S_sat(kp, ws):
    gp = (w**2 / (w**2 + ws**2))[idx]
    return mineig(KU + np.diag(Vn * 2 * kp * gp / x**2))
for kp in (0.5, 1.0, 2.0):
    try:
        ws = brentq(lambda s: S_sat(kp, s), 1e-6, 1.0)
        print(f'(b) saturating form, k_perp={kp}: stable for ws < {ws:.3e} (wall w~0.007 ; equivalent gam = k_perp/ws^2 = {kp/ws**2:.3e})')
    except ValueError as e:
        print(f'(b) k_perp={kp}: no root', S_sat(kp, 1e-6), S_sat(kp, 1.0))
# (d) speeds: u-kinetic K_u/(2c^2) udot^2 ; static (K_u/2)[|grad u|^2 + k_perp |grad_perp u|^2]
for kp in (0.286, 1.0):
    print(f'(d) k_perp={kp}: v_perp/c = {np.sqrt(1+kp):.3f} (inertia K_u/c^2) ; with inertia (1+k_perp)K_u/c^2: v_perp = c, v_par = {1/np.sqrt(1+kp):.3f} c')
