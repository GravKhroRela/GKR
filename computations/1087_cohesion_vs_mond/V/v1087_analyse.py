import os
# v1087_analyse.py -- T1..T5 from v1087_fits.json
import json, numpy as np
from scipy.stats import spearmanr
from scipy.optimize import least_squares
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'v1087_core.py')).read())
D = os.path.dirname(os.path.abspath(__file__)) + '/'
F = json.load(open(D + 'v1087_fits.json'))
KG = ['0', '0.001', '0.003', '0.01', '0.03', '0.1', '0.3', '1', '3', '10', '30']
KT1 = ['0.01', '0.03', '0.1', '0.3', '1', '3']   # protocol grid (plus 0)
rng = np.random.default_rng(1087)
out = {'N': len(F), 'classes': {c: sum(f['cls'] == c for f in F) for c in ['dwarf', 'LSB', 'HSB']}}
c0 = np.array([f['chi2']['0'] for f in F]); cls = np.array([f['cls'] for f in F])
npts = np.array([f['n'] for f in F])
out['chi2_law_total'] = float(c0.sum()); out['npts'] = int(npts.sum())
lines = ['kappa,dchi2_total,boot_lo95,boot_hi95,p_boot_ge0,dchi2_dwarf,dchi2_LSB,dchi2_HSB,rel_HSB,rel_dwarf,rel_LSB,n_improved']
T1 = {}
B = 20000
idx = rng.integers(0, len(F), size=(B, len(F)))
for k in KG[1:]:
    ck = np.array([f['chi2'][k] for f in F]); d = ck - c0
    bs = d[idx].sum(1)
    row = dict(dchi2=float(d.sum()), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)),
               p=float(np.mean(bs >= 0)), n_impr=int((d < 0).sum()))
    for c in ['dwarf', 'LSB', 'HSB']:
        m = cls == c
        row['d_' + c] = float(d[m].sum()); row['rel_' + c] = float(d[m].sum() / c0[m].sum())
    T1[k] = row
    lines.append(f"{k},{row['dchi2']:.2f},{row['lo']:.2f},{row['hi']:.2f},{row['p']:.4f},{row['d_dwarf']:.2f},{row['d_LSB']:.2f},{row['d_HSB']:.2f},{row['rel_HSB']:.4f},{row['rel_dwarf']:.4f},{row['rel_LSB']:.4f},{row['n_impr']}")
open(D + 'v1087_T1.csv', 'w').write('\n'.join(lines) + '\n')
out['T1'] = T1
kret = min(KT1, key=lambda k: T1[k]['dchi2'])
out['kappa_retained'] = float(kret)
kret_ext = min(KG[1:], key=lambda k: T1[k]['dchi2'])
out['kappa_best_extended_grid'] = float(kret_ext)
# best global kappa per class (on protocol grid)
out['kappa_best_per_class'] = {c: float(min(KT1, key=lambda k: T1[k]['d_' + c])) for c in ['dwarf', 'LSB', 'HSB']}
out['kappa_best_per_class_ext'] = {c: float(min(KG[1:], key=lambda k: T1[k]['d_' + c])) for c in ['dwarf', 'LSB', 'HSB']}

# T2
kb = np.array([f['kbest'] for f in F]); edge = np.array([f['edge'] for f in F])
Mb = np.array([f['Mb'] for f in F]); SB = np.array([f['SBeff'] for f in F]); Rd = np.array([f['Rdisk'] for f in F])
dfree = np.array([f['chi2best'] for f in F]) - c0
m = (kb > 0) & (edge == '')
T2 = {'n_kbest_zero_or_lowedge': int(((kb == 0) | (edge == 'low')).sum()), 'n_highedge': int((edge == 'high').sum()),
      'n_interior': int(m.sum()), 'median_kbest_all': float(np.median(kb)),
      'quantiles_kbest_interior': [float(x) for x in np.percentile(kb[m], [16, 50, 84])],
      'dchi2_free_total': float(dfree.sum())}
for c in ['dwarf', 'LSB', 'HSB']:
    mc = m & (cls == c)
    T2['median_kbest_' + c] = float(np.median(kb[mc])) if mc.any() else None
    T2['n_interior_' + c] = int(mc.sum())
for nm, x in [('Mb', Mb), ('SBeff', SB), ('Rdisk', Rd)]:
    mm = m & (x > 0)
    rho, pv = spearmanr(np.log10(x[mm]), np.log10(kb[mm]))
    sl = np.polyfit(np.log10(x[mm]), np.log10(kb[mm]), 1)
    T2['spearman_' + nm] = [float(rho), float(pv)]; T2['slope_logk_vs_log' + nm] = float(sl[0])
out['T2'] = T2
with open(D + 'v1087_T2_per_galaxy.csv', 'w') as f:
    f.write('name,class,Mb_1e9,SBeff,Rdisk,npts,chi2_law,Yd_law,chi2_kret,Yd_kret,kbest,chi2_kbest,edge\n')
    for g in F:
        f.write(f"{g['name']},{g['cls']},{g['Mb']:.4g},{g['SBeff']:.4g},{g['Rdisk']:.3g},{g['n']},{g['chi2']['0']:.3f},{g['Yd']['0']:.3f},"
                f"{g['chi2'][kret]:.3f},{g['Yd'][kret]:.3f},{g['kbest']:.4g},{g['chi2best']:.3f},{g['edge']}\n")

# T3
T3 = {}
for nm in ['DDO154', 'DDO168', 'IC2574', 'NGC2366', 'F568-3', 'NGC3109', 'NGC0925', 'NGC7793']:
    g = [f for f in F if f['name'] == nm]
    if not g:
        T3[nm] = 'absent (cuts or not in SPARC)'; continue
    g = g[0]
    T3[nm] = dict(cls=g['cls'], n=g['n'], chi2_law=g['chi2']['0'], chi2_kret=g['chi2'][kret], kbest=g['kbest'], chi2_kbest=g['chi2best'])
out['T3'] = T3

# T4
out['T4'] = dict(dchi2_HSB=T1[kret]['d_HSB'], rel_HSB=T1[kret]['rel_HSB'], chi2_HSB_law=float(c0[cls == 'HSB'].sum()))

# T5 Burkert
S = {s['name']: s for s in sample()}
def bfit(r, y, w):
    def res(x): return (burkert_v2(r, *x) - y) * w
    best = None
    for lr0 in [0.0, 0.5, 1.0, 1.5]:
        for lrho in [6.5, 7.5, 8.5]:
            sol = least_squares(res, [lrho, lr0], bounds=([3, -2], [12, 3]))
            if best is None or sol.cost < best.cost: best = sol
    return best.x, best
T5 = {}
rows = ['name,kappa,log_rho0r0_model,log_rho0r0_data,diff']
for k in ['0', kret]:
    lm, ld = [], []
    for g in F:
        gal = Galaxy(S[g['name']]); Yd = g['Yd'][k]
        v2m, v2b = gal.vmod2(float(k), Yd)
        w = 1 / (2 * gal.V * gal.eV)
        xm, _ = bfit(gal.r, v2m - v2b, w); xd, _ = bfit(gal.r, gal.V ** 2 - v2b, w)
        a = xm[0] + xm[1] - 6; b = xd[0] + xd[1] - 6   # Msun/kpc^2 -> Msun/pc^2
        lm.append(a); ld.append(b); rows.append(f"{g['name']},{k},{a:.4f},{b:.4f},{a-b:.4f}")
    lm, ld = np.array(lm), np.array(ld)
    T5[k] = dict(median_model=float(np.median(lm)), median_data=float(np.median(ld)),
                 median_paired_diff=float(np.median(lm - ld)), diff_of_medians=float(np.median(lm) - np.median(ld)))
    if k == '0': lm0 = lm
    else: T5['shift_model_vs_law_median_paired'] = float(np.median(lm - lm0))
open(D + 'v1087_T5_burkert.csv', 'w').write('\n'.join(rows) + '\n')
out['T5'] = T5
json.dump(out, open(D + 'v1087_summary.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
