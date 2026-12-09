# Study 1092, E (addendum A): kappa0 continuous and free per galaxy (log10 kappa0 in [-3, log10 30]),
# with distance, inclination and Upsilon_disk free, for n = 2 and the control n = 0.
# Starts from the best grid point of e1092c.json (and its neighbour), Nelder-Mead in 4 parameters.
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

def chi2_4(par, g, n, T):
    lk = par[3]
    if not (LK_LO <= lk <= LK_HI): return 1e12
    return C['chi2'](par[:3], g, 10**lk, n, T)

def fit(args):
    g, n = args
    T = C['TAB'][g['name']]; fits = GRID['galaxies'][g['name']]['fits']
    rows = [f for f in fits if f['n'] == n and f['k0'] > 0]
    rows.sort(key=lambda f: f['chi2'])
    best = None
    for f in rows[:2]:
        st = np.array([f['lY'], f['fD'], f['inc'], np.log10(f['k0'])])
        r = minimize(chi2_4, st, args=(g, n, T), method='Nelder-Mead',
                     options=dict(xatol=1e-3, fatol=1e-2, maxiter=800, initial_simplex=None))
        if best is None or r.fun < best.fun: best = r
    law = fits[0]['chi2']
    return g['name'], dict(n=n, chi2=float(best.fun), lk=float(best.x[3]), lY=float(best.x[0]), fD=float(best.x[1]),
                           inc=float(best.x[2]), chi2_law=float(law), logMb=GRID['galaxies'][g['name']]['logMb'],
                           cls=GRID['galaxies'][g['name']]['cls'])

if __name__ == '__main__':
    jobs = [(g, n) for n in (2, 0) for g in C['L']['GALS']]
    out = {0: {}, 2: {}}
    with Pool(os.cpu_count()) as P:
        for k, (name, r) in enumerate(P.imap_unordered(fit, jobs, chunksize=1)):
            out[r['n']][name] = r; print(k + 1, name, r['n'], flush=True)
    json.dump({str(k): v for k, v in out.items()}, open(os.path.join(HERE, 'e1092d.json'), 'w'), indent=1)
    from scipy.stats import spearmanr
    for n in (2, 0):
        R = out[n]; names = list(R)
        lk = np.array([R[x]['lk'] for x in names]); lM = np.array([R[x]['logMb'] for x in names])
        gain = np.array([R[x]['chi2'] - R[x]['chi2_law'] for x in names])
        sel = gain < -4
        rho, p = spearmanr(lM[sel], lk[sel])
        print(f'n={n}: total dchi2 vs law {gain.sum():.1f}; selected {sel.sum()}; Spearman rho={rho:.3f} p={p:.3g}; '
              f'at low bound {(lk[sel] < LK_LO + 0.01).sum()}, at high bound {(lk[sel] > LK_HI - 0.01).sum()}; '
              f'k0 16/50/84 = {[round(10**np.percentile(lk[sel], q), 3) for q in (16, 50, 84)]}')
