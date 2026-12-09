# v1087r_analyse.py -- analysis of the free D/i/Yd robustness run, compared with fixed-D/i fits (v1087_fits.json)
import json, numpy as np
from scipy.stats import spearmanr
D = '/home/claude/gkr/dossier_1087/V/'
KS = ['0', '0.1', '0.3', '1', '3', '10', '30']
FR = {f['name']: f for f in json.load(open(D + 'v1087r_fits.json'))}
FXo = {f['name']: f for f in json.load(open(D + 'v1087_fits.json'))}
FX = {n: {'chi2': f['chi2_fixed']} for n, f in FR.items()}   # fixed D,i redone with the robust solver
names = sorted(FR)
tab = {n: FR[n] for n in names}
cls = np.array([FR[n]['cls'] for n in names])
logMb = np.log10(np.array([FR[n]['Mb'] for n in names]) * 1e9)
logSB = np.log10(np.array([FR[n]['SBeff'] for n in names]))
out = {'N': len(names), 'class_counts': {c: int((cls == c).sum()) for c in ['dwarf', 'LSB', 'HSB']}}
rng = np.random.default_rng(1087)
NB = 20000

def C(F):
    return np.array([[F[n]['chi2'][k] for k in KS] for n in names])

for lab, F in [('free', FR), ('fixed', FX), ('fixed_old_v1087', FXo)]:
    X = C(F)
    o = {'chi2_law_total': float(X[:, 0].sum())}
    for j, k in enumerate(KS[1:], 1):
        d = X[:, j] - X[:, 0]
        e = {'dchi2': float(d.sum())}
        idx = rng.integers(0, len(d), (NB, len(d)))
        bs = d[idx].sum(1)
        e['P(dchi2>0)'] = float((bs > 0).mean())
        e['CI95'] = [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
        for c in ['dwarf', 'LSB', 'HSB']:
            m = cls == c; dc = d[m]
            bsc = dc[rng.integers(0, m.sum(), (NB, m.sum()))].sum(1)
            e[c] = {'dchi2': float(dc.sum()), 'rel': float(dc.sum() / X[m, 0].sum()), 'P(>0)': float((bsc > 0).mean())}
        o[k] = e
    # per-galaxy best kappa on the 7-point grid
    jb = np.argmin(X, 1)
    kb = np.array([float(KS[j]) for j in jb])
    gain = X[:, 1] - X[np.arange(len(names)), jb]      # chi2(0.1) - chi2(best)
    o['kbest_counts'] = {k: int((kb == float(k)).sum()) for k in KS}
    for thr in [0, 4, 9]:
        m = gain > thr if thr > 0 else np.ones(len(kb), bool)
        r1 = spearmanr(kb[m], logMb[m]); r2 = spearmanr(kb[m], logSB[m])
        o['spearman_gain>%d' % thr] = {'n': int(m.sum()), 'rho_Mb': float(r1[0]), 'p_Mb': float(r1[1]),
                                       'rho_SBeff': float(r2[0]), 'p_SBeff': float(r2[1]),
                                       'n_by_class': {c: int((m & (cls == c)).sum()) for c in ['dwarf', 'LSB', 'HSB']}}
    # (3) do HSB / massive galaxies prefer kappa >= 3 ?
    top = logMb >= np.percentile(logMb, 200 / 3)
    for gl, m in [('HSB', cls == 'HSB'), ('dwarf', cls == 'dwarf'), ('LSB', cls == 'LSB'), ('topMb_tercile', top)]:
        big = m & (kb >= 3)
        o['pref_' + gl] = {'n': int(m.sum()), 'n_kbest>=3': int(big.sum()),
                           'n_kbest>=3_gain>4': int((big & (gain > 4)).sum()), 'n_kbest>=3_gain>9': int((big & (gain > 9)).sum()),
                           'median_gain_vs_0.1_if_kbest>=3': float(np.median(gain[big])) if big.any() else None,
                           'median_gain_vs_0.1_all': float(np.median(gain[m])),
                           'median_kbest': float(np.median(kb[m])),
                           'sum_gain_kbest>=3': float(gain[big].sum())}
    # direct: chi2(3) - chi2(0.1) per HSB galaxy, median
    for gl, m in [('HSB', cls == 'HSB'), ('topMb_tercile', top)]:
        o['median_chi2(3)-chi2(0.1)_' + gl] = float(np.median(X[m, 4] - X[m, 1]))
    o['_kb'] = kb.tolist(); o['_gain'] = gain.tolist()
    out[lab] = o

# nuisance parameters at kappa = 0.1 (free run)
import sys; sys.path.insert(0, D)
exec(open(D + 'v1087_core.py').read())
T = read_table()
pullD = np.array([(FR[n]['par']['0.1']['D'] - T[n]['D']) / T[n]['e_D'] for n in names])
pulli = np.array([(FR[n]['par']['0.1']['i'] - T[n]['Inc']) / max(T[n]['e_Inc'], 1) for n in names])
out['pulls_0.1'] = {'median_|pullD|': float(np.median(np.abs(pullD))), 'median_|pulli|': float(np.median(np.abs(pulli))),
                    'frac_|pullD|>2': float((np.abs(pullD) > 2).mean()), 'frac_|pulli|>2': float((np.abs(pulli) > 2).mean())}
# change of best kappa free vs fixed
kbF, kbX = np.array(out['free']['_kb']), np.array(out['fixed']['_kb'])
out['kbest_free_vs_fixed'] = {'same': int((kbF == kbX).sum()), 'higher_free': int((kbF > kbX).sum()), 'lower_free': int((kbF < kbX).sum()),
                              'spearman_kbest_free_fixed': float(spearmanr(kbF, kbX)[0])}
out['solver'] = {'nbad': int(sum(FR[n]['nbad'] for n in names)), 'worst_res': float(max(FR[n]['worst_res'] for n in names)), 'nfail': int(sum(FR[n]['nfail'] for n in names))}
out['top5_gain_free_0.1'] = sorted([(n, FR[n]['cls'], round(FR[n]['chi2']['0.1'] - FR[n]['chi2']['0'], 1)) for n in names], key=lambda t: t[2])[:5]
out['top5_worsen_free_0.3'] = sorted([(n, FR[n]['cls'], round(FR[n]['chi2']['0.3'] - FR[n]['chi2']['0'], 1)) for n in names], key=lambda t: -t[2])[:5]
# per-galaxy CSV
with open(D + 'v1087r_per_galaxy.csv', 'w') as f:
    f.write('name,class,logMb,logSBeff,' + ','.join('chi2_free_k' + k for k in KS) + ',kbest_free,gain_vs_0.1_free,kbest_fixed,gain_vs_0.1_fixed,D_0.1,i_0.1,Yd_0.1\n')
    for j, n in enumerate(names):
        p = FR[n]['par']['0.1']
        f.write('%s,%s,%.3f,%.3f,' % (n, FR[n]['cls'], logMb[j], logSB[j]) + ','.join('%.3f' % FR[n]['chi2'][k] for k in KS)
                + ',%g,%.3f,%g,%.3f,%.3f,%.2f,%.3f\n' % (kbF[j], out['free']['_gain'][j], kbX[j], out['fixed']['_gain'][j], p['D'], p['i'], p['Yd']))
for lab in ['free', 'fixed', 'fixed_old_v1087']:
    del out[lab]['_kb']; del out[lab]['_gain']
json.dump(out, open(D + 'v1087r_summary.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
