# Study 1092, E: analysis of e1092c.json (tests T1, T2, T3 of the protocol).
import os, json
import numpy as np
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, 'e1092c.json')))
models = [tuple(m) for m in D['models']]; R = D['galaxies']; names = list(R)
C = np.array([[f['chi2'] for f in R[nm]['fits']] for nm in names])
cls = np.array([R[nm]['cls'] for nm in names]); lM = np.array([R[nm]['logMb'] for nm in names])
law = C[:, 0]; rng = np.random.default_rng(10921); out = {'n_gal': len(names)}
K0S = sorted({k for k, n in models if k > 0})
for n in (0, 1, 2):
    idx = [j for j, (k, nn) in enumerate(models) if nn == n and k > 0]
    t1 = {}
    for j in idx:
        d = C[:, j] - law
        bs = np.array([d[rng.integers(0, len(d), len(d))].sum() for _ in range(5000)])
        t1[str(models[j][0])] = dict(dchi2=float(d.sum()), frac_bootstrap_worse=float(np.mean(bs > 0)),
                                     by_class={c: float(d[cls == c].sum()) for c in ('dwarf', 'LSB', 'HSB')})
    jbest = idx[int(np.argmin([C[:, j].sum() for j in idx]))]
    # T2: per-galaxy preferred kappa0 (grid includes the law, k0 = 0)
    grid = [0] + idx; kg = np.array([0.0] + [models[j][0] for j in idx])
    sub = C[:, grid]; best = kg[np.argmin(sub, axis=1)]; bmin = sub.min(axis=1)
    lk = np.log10(np.where(best > 0, best, 1e-3))
    def corr(sel):
        if sel.sum() < 4: return None
        rho, p = spearmanr(lM[sel], lk[sel])
        return dict(n=int(sel.sum()), rho=float(rho), p=float(p),
                    k0_pct_16_50_84=[float(np.percentile(best[sel], q)) for q in (16, 50, 84)],
                    n_at_top=int((best[sel] == K0S[-1]).sum()))
    t2 = dict(main_gain_vs_law_gt4=corr(bmin - law < -4),
              control_gain_vs_global_gt4=corr(bmin - C[:, jbest] < -4),
              control_gain_vs_global_gt9=corr(bmin - C[:, jbest] < -9),
              by_class_median_k0={c: float(np.median(best[cls == c])) for c in ('dwarf', 'LSB', 'HSB')})
    out[f'n={n}'] = dict(T1=t1, best_global_k0=models[jbest][0], best_global_dchi2=float((C[:, jbest] - law).sum()), T2=t2)
# loss of each n's best global versus n = 0's best global
b0 = out['n=0']['best_global_dchi2']
for n in (1, 2): out[f'n={n}']['dchi2_vs_n0_best'] = out[f'n={n}']['best_global_dchi2'] - b0
T3 = {}
for nm in ('DDO154', 'DDO168', 'IC2574', 'NGC3109', 'NGC2403', 'NGC3198', 'NGC2841', 'UGC02953', 'NGC7814'):
    if nm in R: T3[nm] = dict(cls=R[nm]['cls'], logMb=R[nm]['logMb'],
                              chi2={f"k0={k},n={n}": round(c, 1) for (k, n), c in zip(models, C[names.index(nm)])})
out['T3'] = T3
json.dump(out, open(os.path.join(HERE, 'e1092_summary.json'), 'w'), indent=1)
with open(os.path.join(HERE, 'e1092_table_per_galaxy.csv'), 'w') as f:
    f.write('galaxy,class,logMb,' + ','.join(f'chi2_k0={k}_n={n}' for k, n in models) + '\n')
    for i, nm in enumerate(names):
        f.write(f"{nm},{cls[i]},{lM[i]:.3f}," + ','.join(f'{v:.2f}' for v in C[i]) + '\n')
print(json.dumps({k: v for k, v in out.items() if k != 'T3'}, indent=1))
