# v1087_run.py -- per-galaxy fits on a kappa grid + free-kappa refinement (T1, T2, T3 inputs)
import json, os, sys, time
import numpy as np
from multiprocessing import Pool
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'v1087_core.py')).read())
from scipy.optimize import minimize_scalar as _ms

KGRID = [0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30]
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'v1087_fits.json')

def work(gd):
    t = time.time()
    G_ = Galaxy(gd)
    res = {'name': gd['name'], 'cls': gd['cls'], 'Mb': gd['Mb'], 'SBeff': gd['SBeff'], 'Rdisk': gd['Rdisk'],
           'n': int(len(G_.r)), 'chi2': {}, 'Yd': {}, 'maxit': {}}
    for k in KGRID:
        c, y = G_.fit(k)
        res['chi2'][str(k)] = float(c); res['Yd'][str(k)] = float(y)
        res['maxit'][str(k)] = int(getattr(G_, 'last_it', 0))
    # free kappa: refine around best grid point in log10 kappa
    ks = KGRID[1:]
    cs = [res['chi2'][str(k)] for k in ks]
    j = int(np.argmin(cs))
    if res['chi2']['0'] <= min(cs) and j == 0:
        res['kbest'] = 0.0; res['chi2best'] = res['chi2']['0']; res['Ydbest'] = res['Yd']['0']; res['edge'] = 'low'
    else:
        lo = np.log10(ks[max(j - 1, 0)]); hi = np.log10(ks[min(j + 1, len(ks) - 1)])
        r = _ms(lambda lk: G_.fit(10 ** lk)[0], bounds=(lo, hi), method='bounded', options={'xatol': 0.01})
        kb = 10 ** r.x; cb, yb = G_.fit(kb)
        if cb > min(cs):
            kb, cb, yb = ks[j], min(cs), res['Yd'][str(ks[j])]
        res['kbest'] = float(kb); res['chi2best'] = float(cb); res['Ydbest'] = float(yb)
        res['edge'] = 'high' if j == len(ks) - 1 else ('low' if j == 0 else '')
    res['nfail'] = int(getattr(G_, 'nfail', 0))
    res['time'] = time.time() - t
    return res

if __name__ == '__main__' or True:
    S = sample()
    with Pool(min(os.cpu_count(), 16)) as pool:
        out = pool.map(work, S, chunksize=1)
    json.dump(out, open(OUT, 'w'), indent=1)
    print('done', len(out), 'total time per gal median', np.median([o['time'] for o in out]))
