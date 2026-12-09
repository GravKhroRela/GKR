# Study 1092, E (addendum B): as e1092d (kappa0 continuous per galaxy) but the distance is fixed at the
# catalogue value (f_D = 1); inclination and Upsilon_disk stay free with the same priors. n = 2, control n = 0,
# and the law alone refitted the same way.
import sys, os, json, runpy
import numpy as np
from scipy.optimize import minimize
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
SPARC = sys.argv[1]
sys.argv = [sys.argv[0], SPARC]
C = runpy.run_path(os.path.join(HERE, 'e1092c.py'), run_name='lib')
GRID = json.load(open(os.path.join(HERE, 'e1092c.json')))
LK_LO, LK_HI = -3.0, np.log10(30.0)

def chi2_fixedD(par, g, n, T, law):
    lY, inc = par[0], par[1]
    if law: return C['chi2']([lY, 1.0, inc], g, 0.0, 0, T)
    lk = par[2]
    if not (LK_LO <= lk <= LK_HI): return 1e12
    return C['chi2']([lY, 1.0, inc], g, 10**lk, n, T)

def fit(args):
    g, n = args
    T = C['TAB'][g['name']]; fits = GRID['galaxies'][g['name']]['fits']
    if n == 'law':
        st = np.array([fits[0]['lY'], fits[0]['inc']])
        r = minimize(chi2_fixedD, st, args=(g, 0, T, True), method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-2, maxiter=600))
        return g['name'], dict(n='law', chi2=float(r.fun))
    rows = sorted([f for f in fits if f['n'] == n and f['k0'] > 0], key=lambda f: f['chi2'])
    starts = [[f['lY'], f['inc'], np.log10(f['k0'])] for f in rows[:2]] + [[0.0, T['i'], LK_HI - 0.05], [0.0, T['i'], -2.0]]
    best = None
    for st in starts:
        r = minimize(chi2_fixedD, np.array(st), args=(g, n, T, False), method='Nelder-Mead',
                     options=dict(xatol=1e-3, fatol=1e-2, maxiter=800))
        if best is None or r.fun < best.fun: best = r
    # profile values at kappa0 = 30 and 0.1 (inclination and Upsilon re-optimised)
    prof = {}
    for k0 in (0.1, 30.0):
        r = minimize(lambda p: chi2_fixedD([p[0], p[1], np.log10(k0)], g, n, T, False), best.x[:2], method='Nelder-Mead',
                     options=dict(xatol=1e-3, fatol=1e-2, maxiter=400))
        prof[str(k0)] = float(r.fun)
    return g['name'], dict(n=n, chi2=float(best.fun), lk=float(best.x[2]), lY=float(best.x[0]), inc=float(best.x[1]),
                           chi2_k0_0p1=prof['0.1'], chi2_k0_30=prof['30.0'],
                           logMb=GRID['galaxies'][g['name']]['logMb'], cls=GRID['galaxies'][g['name']]['cls'])

if __name__ == '__main__':
    jobs = [(g, n) for n in (2, 0, 'law') for g in C['L']['GALS']]
    out = {'2': {}, '0': {}, 'law': {}}
    with Pool(os.cpu_count()) as P:
        for k, (name, r) in enumerate(P.imap_unordered(fit, jobs, chunksize=1)):
            out[str(r['n'])][name] = r; print(k + 1, name, r['n'], flush=True)
    json.dump(out, open(os.path.join(HERE, 'e1092e.json'), 'w'), indent=1)
    print('done')
