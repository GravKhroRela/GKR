"""Dossier 1118 (V): robustness checks.
(a) ODE step: chi2 of the I1/I2 best fits recomputed with hmax=0.01 vs 0.03.
(b) Alternative Mb for I1: Mb = Vbar^2 r/G at the last point (fixed Upsilon, errV) instead of the luminosity budget.
(c) I1 with sigma^4 = G Mb a0/4 but a0 replaced by 1.2e-10 (sensitivity of the normalisation)."""
import sys, glob, pickle
sys.path.insert(0, '/home/claude/gkr/dossier_1118/V')
import numpy as np
import v1118_core as c
D = '/home/claude/gkr/dossier_1118/V/'
runs = [pickle.load(open(f, 'rb')) for f in sorted(glob.glob(D + 'fits/*.pkl'))]
out = open(D + 'out_checks.txt', 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n')
cf = (False, 0.0)
# (a)
dif = []
for r in runs[::10]:
    g = r['gal']
    for h in (0.03, 0.01):
        S = c.IsoSolver(g, hmax=h)
        for m in ('I1', 'I2'):
            f = r[cf][m]
            Mc = S.Mc(np.array([f['rho0']]), np.array([f['sig'] ** 2]), 0.5, 0.7)[:, 0]
            V2 = g['Vg'] * abs(g['Vg']) + 0.5 * g['Vd'] * abs(g['Vd']) + 0.7 * g['Vb'] * abs(g['Vb']) + c.G * Mc / g['r']
            ch = np.sum(((np.sqrt(np.clip(V2, 0, None)) - g['V']) / g['e']) ** 2)
            dif.append((g['name'], m, h, ch))
tab = {}
for n, m, h, ch in dif: tab.setdefault((n, m), {})[h] = ch
P('(a) ODE step check: max |chi2(h=0.01)/chi2(h=0.03)-1| over %d fits = %.2e' % (len(tab), max(abs(v[0.01] / v[0.03] - 1) for v in tab.values())))
P('    max |chi2(h=0.03) - stored chi2| = %.2e' % max(abs(tab[(r['gal']['name'], m)][0.03] - r[cf][m]['chi2']) for r in runs[::10] for m in ('I1', 'I2')))

# (b),(c): refit I1 (1D in rho0) with alternative sigma
LNRHO = np.log(np.logspace(2, 12, 41))
def fit_I1(g, sig2):
    S = c.IsoSolver(g, hmax=0.03)
    Vb2 = g['Vg'] * abs(g['Vg']) + 0.5 * g['Vd'] * abs(g['Vd']) + 0.7 * g['Vb'] * abs(g['Vb'])
    def f(P):
        Mc = S.Mc(np.exp(P[:, 0]), np.full(len(P), sig2), 0.5, 0.7)
        V = np.sqrt(np.clip(Vb2[:, None] + c.G * Mc / g['r'][:, None], 0, None))
        return np.sum(((V - g['V'][:, None]) / g['e'][:, None]) ** 2, axis=0)
    p, ch, _ = c.zoom_min(f, [LNRHO], nstart=3, K=7)
    return ch
res = {'base': [], 'Mb_dyn': [], 'a0_1.2': []}
for r in runs:
    g = r['gal']
    N = len(g['r'])
    Vb2 = g['Vg'] * abs(g['Vg']) + 0.5 * g['Vd'] * abs(g['Vd']) + 0.7 * g['Vb'] * abs(g['Vb'])
    Mb_dyn = max(Vb2[-1] * g['r'][-1] / c.G, 1e6)
    Mb = r[cf]['I1']['Mb']
    res['base'].append(r[cf]['I1']['chi2'] / (N - 1))
    res['Mb_dyn'].append(fit_I1(g, np.sqrt(c.G * Mb_dyn * c.A0 / 4)) / (N - 1))
    a12 = 1.2e-10 * 3.085677581e19 / 1e6
    res['a0_1.2'].append(fit_I1(g, np.sqrt(c.G * Mb * a12 / 4)) / (N - 1))
L = np.array([r[cf]['L']['chi2nu'] for r in runs])
for k, v in res.items():
    v = np.array(v)
    P('(b/c) I1 variant %-7s : median chi2nu = %.2f (ratio to median L %.2f) ; I1 better than L in chi2 for %d/%d' % (k, np.median(v), np.median(v) / np.median(L), np.sum(v < L), len(L)))
out.close()
