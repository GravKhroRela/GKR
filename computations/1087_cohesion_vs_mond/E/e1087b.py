# Study 1087, E (part b): significance, per-galaxy kappa, named cores, and rho0 r0 (method of study 1085)
import sys, os, json, runpy
import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
SPARC = sys.argv[1] if len(sys.argv) > 1 else 'data/sparc'
sys.argv = [sys.argv[0], SPARC]
L = runpy.run_path(os.path.join(HERE, 'e1087.py'), run_name='lib')
D = json.load(open(os.path.join(HERE, 'e1087_grid.json')))
K = np.array(D['kappas']); names = list(D['galaxies']); gal = D['galaxies']
M = np.array([gal[n]['chi2_min_over_Y'] for n in names]); cls = np.array([gal[n]['cls'] for n in names])
lM = np.array([gal[n]['logMb'] for n in names])
out = {}

# global optimum on the grid, with a parabola in log kappa around the best grid point
tot = M.sum(axis=0); kb = int(np.argmin(tot[1:]) + 1)
lk = np.log10(K[kb-1:kb+2]); c = np.polyfit(lk, tot[kb-1:kb+2], 2)
out['kappa_global_best'] = float(10**(-c[1]/(2*c[0])))
out['dchi2_total_by_kappa'] = {str(k): float(tot[i] - tot[0]) for i, k in enumerate(K)}
# bootstrap over galaxies of dchi2 at kappa = 0.1 and 0.3
rng = np.random.default_rng(1087)
for kk in (0.1, 0.3):
    i = int(np.where(K == kk)[0][0]); d = M[:, i] - M[:, 0]
    bs = [d[rng.integers(0, len(d), len(d))].sum() for _ in range(5000)]
    out[f'bootstrap_dchi2_kappa{kk}'] = dict(median=float(np.median(bs)), hi95=float(np.percentile(bs, 97.5)),
                                             frac_positive=float(np.mean(np.array(bs) > 0)),
                                             n_improved=int((d < -1).sum()), n_worse=int((d > 1).sum()), n=len(d))
    out[f'by_class_kappa{kk}'] = {cc: dict(n=int((cls == cc).sum()), dchi2=float(d[cls == cc].sum()),
                                          n_improved=int((d[cls == cc] < -1).sum()), n_worse=int((d[cls == cc] > 1).sum()))
                                  for cc in ('dwarf', 'LSB', 'HSB')}
# per-galaxy best kappa (grid), only where the improvement is real (dchi2 < -4 vs kappa=0)
best = K[np.argmin(M, axis=1)]; gain = M.min(axis=1) - M[:, 0]
sel = (gain < -4) & (best > 0)
out['per_galaxy'] = dict(n_with_real_gain=int(sel.sum()),
                         median_best_kappa_by_class={cc: (float(np.median(best[sel & (cls == cc)])) if (sel & (cls == cc)).any() else None)
                                                     for cc in ('dwarf', 'LSB', 'HSB')},
                         slope_logkappa_vs_logMb=(float(np.polyfit(lM[sel], np.log10(best[sel]), 1)[0]) if sel.sum() > 3 else None))
# named galaxies
NAMED = ['DDO154', 'DDO168', 'IC2574', 'NGC2366', 'F568-3', 'NGC3109', 'NGC0925', 'NGC7793', 'NGC2403', 'DDO064', 'UGC05750']
out['named'] = {n: dict(cls=gal[n]['cls'], chi2_by_kappa=[round(v, 1) for v in gal[n]['chi2_min_over_Y']], npts=gal[n]['npts'])
                for n in NAMED if n in gal}

# T5: rho0 r0 with the method of 1085, at kappa = 0, 0.1, 0.3 (best Upsilon of each model kept)
Gc = L['G']
def burkert_V2(r, lrho, lr0):
    x = r/10**lr0; m = np.log(1 + x*x) + 2*np.log(1 + x) - 2*np.arctan(x)
    return Gc*np.pi*10**lrho*10**(3*lr0)*m/r
def fitB(r, Vh2, w):
    best_ = None
    for lr0 in np.linspace(-1.3, 2.3, 19):
        x = r/10**lr0; m = np.log(1 + x*x) + 2*np.log(1 + x) - 2*np.arctan(x); b = Gc*np.pi*10**(3*lr0)*m/r
        A = np.sum(w*w*b*Vh2)/np.sum(w*w*b*b)
        if A <= 0: continue
        res = least_squares(lambda q: w*(burkert_V2(r, *q) - Vh2), [np.clip(np.log10(A), 0.1, 13.9), lr0], bounds=([0, -1.5], [14, 2.7]))
        if best_ is None or res.cost < best_.cost: best_ = res
    return None if best_ is None else (best_.x[0] + best_.x[1] - 6, best_.x[1] > 2.65 or best_.x[1] < -1.45)
T5 = {}
for kk in (0.0, 0.1, 0.3):
    ik = int(np.where(K == kk)[0][0]); diffs = []; mods = []; dats = []
    for g in L['GALS']:
        ud = gal[g['name']]['bestY'][ik]
        Vbar2 = np.abs(g['Vg'])*g['Vg'] + ud*np.abs(g['Vd'])*g['Vd'] + 1.4*ud*np.abs(g['Vb'])*g['Vb']
        gbf = L['make_gb'](g['r'], Vbar2); x, p = L['solve_cohesion'](gbf, 2.0*g['r'][-1], kk)
        Vm2 = (gbf(g['r']) + np.interp(g['r'], x, p))*g['r']
        w = 1.0/(2*np.maximum(g['Vo'], 1.0)*g['eV'])
        fm = fitB(g['r'], Vm2 - Vbar2, w); fd = fitB(g['r'], g['Vo']**2 - Vbar2, w)
        if fm is None or fd is None or fm[1] or fd[1]: continue
        mods.append(fm[0]); dats.append(fd[0]); diffs.append(fm[0] - fd[0])
    T5[str(kk)] = dict(n=len(diffs), model_median=float(np.median(mods)), data_median=float(np.median(dats)),
                       paired_median=float(np.median(diffs)))
out['T5_rho0r0'] = T5
json.dump(out, open(os.path.join(HERE, 'e1087b.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
