"""Check of the vectorised PSolver (A1 model) against scipy solve_ivp (LSODA, tight tolerances) on real galaxies."""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1118/V')
import numpy as np
from scipy.integrate import solve_ivp
import v1118_core as c
gal = {g['name']: g for g in c.load_sample()}
for name, rho0, sig, eta in [('NGC3198', 5e7, 90.0, 0.0), ('DDO154', 2e7, 30.0, 0.0), ('NGC3198', 5e7, 70.0, 0.5), ('UGC02953', 1e9, 200.0, 0.0)]:
    g = gal[name]; S = c.PSolver(g, hmax=0.03)
    M, ok = S.Mc(np.array([rho0]), np.array([sig ** 2]), 0.5, 0.7, eta=eta)
    s = lambda V: V * np.abs(V)
    V2 = s(g['Vg']) + 0.5 * s(g['Vd']) + 0.7 * s(g['Vb'])
    rt = np.geomspace(1e-5, g['r'][-1] * 1.01, 20000); Pt = c.phi_component(g['r'], V2, rt)
    Pb = lambda rr: np.interp(rr, rt, Pt)
    def f(r, y):
        Mc, Ph, W = y
        gc = c.G * Mc / r ** 2
        return [4 * np.pi * r ** 2 * rho0 * np.exp(-(Pb(r) + (1 - eta) * Ph - W) / sig ** 2), gc, c.Vp_safe(gc)]
    r0 = 1e-4
    sol = solve_ivp(f, [r0, g['r'][-1]], [4 * np.pi / 3 * rho0 * r0 ** 3, 2 * np.pi / 3 * c.G * rho0 * r0 ** 2, 0.0],
                    t_eval=g['r'], rtol=1e-9, atol=1e-6, method='DOP853')
    if sol.status != 0 or sol.y.shape[1] != len(g['r']):
        print('%-9s rho0=%.1e sig=%5.1f eta=%.1f PSolver valid=%s ; solve_ivp stopped at r=%.3g kpc (%s) -> consistent if valid=False' % (name, rho0, sig, eta, ok[0], sol.t[-1], sol.message)); continue
    print('%-9s rho0=%.1e sig=%5.1f eta=%.1f valid=%s  max rel diff M_c(data radii) = %.2e  (gc_max/a0=%.2f)'
          % (name, rho0, sig, eta, ok[0], np.max(np.abs(M[:, 0] / sol.y[0] - 1)), np.max(c.G * sol.y[0] / g['r'] ** 2) / c.A0))
