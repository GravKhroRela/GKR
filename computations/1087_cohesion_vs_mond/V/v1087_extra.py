import os
# v1087_extra.py -- robustness (grid N=6000, outer boundary 8x) for kappa 0,0.1,0.3 ; T5 at 0.1 ; top contributors
import json, numpy as np
from multiprocessing import Pool
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'v1087_core.py')).read())
from scipy.optimize import least_squares
D = os.path.dirname(os.path.abspath(__file__)) + '/'
F = json.load(open(D + 'v1087_fits.json'))
S = {s['name']: s for s in sample()}

def work(name):
    g = Galaxy(S[name], N=6000, Rfac=8.0)
    return [g.fit(k)[0] for k in [0, 0.1, 0.3]]

def bfit(r, y, w):
    def res(x): return (burkert_v2(r, *x) - y) * w
    best = None
    for lr0 in [0.0, 0.5, 1.0, 1.5]:
        for lrho in [6.5, 7.5, 8.5]:
            sol = least_squares(res, [lrho, lr0], bounds=([3, -2], [12, 3]))
            if best is None or sol.cost < best.cost: best = sol
    return best.x

if True:
    out = {}
    names = [f['name'] for f in F]
    with Pool(2) as p:
        R = np.array(p.map(work, names, chunksize=1))
    c0 = np.array([f['chi2']['0'] for f in F])
    out['robust_N6000_R8'] = {'dchi2_0.1': float((R[:, 1] - R[:, 0]).sum()), 'dchi2_0.3': float((R[:, 2] - R[:, 0]).sum()),
                              'max_abs_change_chi2_law': float(np.max(np.abs(R[:, 0] - c0)))}
    for k in ['0.1', '0.3']:
        d = np.array([f['chi2'][k] - f['chi2']['0'] for f in F])
        o = np.argsort(d)
        out['top5_improve_' + k] = [(names[i], F[i]['cls'], round(float(d[i]), 1)) for i in o[:5]]
        out['top5_worsen_' + k] = [(names[i], F[i]['cls'], round(float(d[i]), 1)) for i in o[::-1][:5]]
        out['share_of_total_from_top5_' + k] = float(d[o[:5]].sum() / d.sum())
        out['dchi2_without_top5_' + k] = float(d[o[5:]].sum())
    # T5 at kappa = 0.1
    lm, ld, lm0 = [], [], []
    for f in F:
        gal = Galaxy(S[f['name']]); w = 1 / (2 * gal.V * gal.eV)
        v2m, v2b = gal.vmod2(0.1, f['Yd']['0.1'])
        xm = bfit(gal.r, v2m - v2b, w); xd = bfit(gal.r, gal.V ** 2 - v2b, w)
        lm.append(xm.sum() - 6); ld.append(xd.sum() - 6)
    lm, ld = np.array(lm), np.array(ld)
    t5 = np.genfromtxt(D + 'v1087_T5_burkert.csv', delimiter=',', names=True, dtype=None, encoding=None)
    l0 = np.array([r['log_rho0r0_model'] for r in t5 if float(r['kappa']) == 0])
    out['T5_0.1'] = dict(median_model=float(np.median(lm)), median_data=float(np.median(ld)),
                         median_paired_diff=float(np.median(lm - ld)), diff_of_medians=float(np.median(lm) - np.median(ld)),
                         shift_model_vs_law_median_paired=float(np.median(lm - l0)))
    json.dump(out, open(D + 'v1087_extra.json', 'w'), indent=1)
    print(json.dumps(out, indent=1))
