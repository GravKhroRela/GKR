"""Dossier 1118 (V): statistics from fits/*.pkl -> out_v1118.txt and v1118_fits.csv"""
import sys, glob, pickle
sys.path.insert(0, '/home/claude/gkr/dossier_1118/V')
import numpy as np
import v1118_core as c

D = '/home/claude/gkr/dossier_1118/V/'
runs = [pickle.load(open(f, 'rb')) for f in sorted(glob.glob(D + 'fits/*.pkl'))]
MODELS = ['L', 'I1', 'I2', 'NFW']
CFGS = [(False, 0.0), (False, 0.05), (True, 0.0), (True, 0.05)]
CFGNAME = {(False, 0.0): 'Y fixes, errV', (False, 0.05): 'Y fixes, plancher 5%',
           (True, 0.0): 'V2 (Y libres), errV', (True, 0.05): 'V2 (Y libres), plancher 5%'}
out = open(D + 'out_v1118.txt', 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n')

def flags(g, Mb):
    return dict(bulge=g['hasbul'] and g['Lbul'] > 0.1 * (g['Lbul'] + g['Ldisk']),
                dwarf=Mb < 1e9, LSB=g['SBdisk'] < 100.0, HSB=g['SBdisk'] >= 100.0)

P('N galaxies =', len(runs), '; N points =', sum(len(r['gal']['r']) for r in runs))
P('with bulge component:', sum(r['gal']['hasbul'] for r in runs))

# ---------------------------------------------------------------- chi2 medians, BIC
for cf in CFGS:
    P('\n==== config:', CFGNAME[cf])
    cn = {m: np.array([r[cf][m]['chi2nu'] for r in runs]) for m in MODELS}
    P('median chi2_nu: ' + '  '.join('%s=%.2f' % (m, np.nanmedian(cn[m])) for m in MODELS))
    P('  ratio med I1/L = %.2f ; I2/L = %.2f ; NFW/L = %.2f' % tuple(np.nanmedian(cn[m]) / np.nanmedian(cn['L']) for m in ['I1', 'I2', 'NFW']))
    P('  quartiles: ' + '  '.join('%s=[%.2f,%.2f]' % (m, *np.nanpercentile(cn[m], [25, 75])) for m in MODELS))
    bic = {m: np.array([r[cf][m]['BIC'] for r in runs]) for m in MODELS}
    for a, b in [('I1', 'L'), ('I2', 'L'), ('NFW', 'L'), ('I2', 'I1'), ('I2', 'NFW')]:
        d = bic[a] - bic[b]
        P('  sum dBIC(%s-%s) = %+.0f ; median %+.1f ; %s better (dBIC<-6): %d ; %s better (>6): %d ; undecided %d'
          % (a, b, d.sum(), np.median(d), a, (d < -6).sum(), b, (d > 6).sum(), (abs(d) <= 6).sum()))

# ---------------------------------------------------------------- residuals vs r/rM and gb/a0
rbins = np.array([0, 0.25, 0.5, 1, 2, 3, 5, 10, 1e9])
gbins = 10 ** np.array([-3, -2, -1.5, -1, -0.5, 0, 0.5, 1, 3])
def resid_tables(cf):
    T = {}
    for m in MODELS:
        perg_r = [[] for _ in range(len(rbins) - 1)]
        perg_g = [[] for _ in range(len(gbins) - 1)]
        trans = {}
        for r in runs:
            g = r['gal']; f = r[cf][m]
            Mb = r[cf]['L']['Mb'] if m == 'L' else f['Mb']
            rM = np.sqrt(c.G * Mb / c.A0)
            res = np.log(np.clip(f['Vmod'], 1e-3, None) / g['V'])
            Vb2 = g['Vg'] * abs(g['Vg']) + f['Yd'] * g['Vd'] * abs(g['Vd']) + f['Yb'] * g['Vb'] * abs(g['Vb'])
            gb = Vb2 / g['r'] / c.A0
            x = g['r'] / rM
            for i in range(len(rbins) - 1):
                s = (x >= rbins[i]) & (x < rbins[i + 1])
                if s.any(): perg_r[i].append(res[s].mean())
            for i in range(len(gbins) - 1):
                s = (gb >= gbins[i]) & (gb < gbins[i + 1])
                if s.any(): perg_g[i].append(res[s].mean())
            s = (x >= 1) & (x <= 3)
            if s.any(): trans[g['name']] = res[s].mean()
        T[m] = (perg_r, perg_g, trans)
    return T

for cf in [(False, 0.0), (True, 0.0)]:
    T = resid_tables(cf)
    P('\n==== residuals median over galaxies of <ln(Vmod/Vobs)>_bin, config', CFGNAME[cf])
    P('r/rM bin      ' + ''.join('%9s' % m for m in MODELS) + '   Ngal')
    for i in range(len(rbins) - 1):
        P('[%5.2f,%5.2g)' % (rbins[i], rbins[i + 1]) + ''.join('%+9.3f' % (np.median(T[m][0][i]) if T[m][0][i] else np.nan) for m in MODELS) + '   %d' % len(T['L'][0][i]))
    P('gb/a0 bin     ' + ''.join('%9s' % m for m in MODELS) + '   Ngal')
    for i in range(len(gbins) - 1):
        P('[%6.3g,%6.3g)' % (gbins[i], gbins[i + 1]) + ''.join('%+9.3f' % (np.median(T[m][1][i]) if T[m][1][i] else np.nan) for m in MODELS) + '   %d' % len(T['L'][1][i]))
    for m in MODELS: T[m] = (T[m][0], T[m][1], np.array(list(T[m][2].values())), T[m][2])
    P('transition r in [rM,3rM]: median over galaxies (N=%d): ' % len(T['L'][2]) + '  '.join('%s=%+.3f' % (m, np.median(T[m][2])) for m in MODELS))
    P('   median |resid| in transition: ' + '  '.join('%s=%.3f' % (m, np.median(abs(T[m][2]))) for m in MODELS))
    P('   fraction of galaxies with |resid|>0.05 in transition: ' + '  '.join('%s=%.2f' % (m, np.mean(abs(T[m][2]) > 0.05)) for m in MODELS))
    # paired difference I1-L in transition
    P('   median (I1 - L) transition residual: %+.3f' % np.median([T['I1'][3][k] - T['L'][3][k] for k in T['I1'][3] if k in T['L'][3]]))

# ---------------------------------------------------------------- RAR scatter
for cf in [(False, 0.0), (True, 0.0)]:
    P('\n==== RAR scatter of log g_obs - log g_mod (dex), config', CFGNAME[cf])
    for cut in (False, True):
        line = []
        for m in MODELS:
            d = []
            for r in runs:
                g = r['gal']; Vm = r[cf][m]['Vmod']
                s = np.ones(len(g['r']), bool) if not cut else (g['e'] / g['V'] < 0.1)
                s &= Vm > 0
                d.append(2 * np.log10(g['V'][s] / Vm[s]))
            d = np.concatenate(d)
            line.append('%s: sd=%.3f mad*1.48=%.3f mean=%+.3f (n=%d)' % (m, d.std(), 1.4826 * np.median(abs(d - np.median(d))), d.mean(), len(d)))
        P(('  [errV/V<0.1] ' if cut else '  [all points] ') + ' | '.join(line))
# RAR with law and Ups fixed is the "zero parameter" comparison; models I/NFW are fitted per galaxy.

# ---------------------------------------------------------------- sigma(Mb) from I2
def sigfit(cf, constrained_only):
    lM, ls, w, names = [], [], [], []
    for r in runs:
        f = r[cf]['I2']; g = r['gal']
        lo = hi = np.nan
        fp = r[(False, cf[1])]['I2']          # sigma profile computed in the fixed-Upsilon config
        sg, pr = fp['sig_profile']; ok = pr - pr.min() < 1.0
        lo, hi = sg[ok].min(), sg[ok].max()
        constrained = (lo > sg[0] * 1.001) and (hi < sg[-1] * 0.999) and np.log10(hi / lo) < 0.3
        # halo must matter at last point
        frac = f['Vc2_halo'][-1] / max(f['Vmod'][-1] ** 2, 1e-9)
        if constrained_only and (not constrained or frac < 0.2):
            continue
        lM.append(np.log10(f['Mb'])); ls.append(np.log10(f['sig']))
        w.append(np.log10(hi / lo) / 2 if np.isfinite(lo) else np.nan); names.append(g['name'])
    return np.array(lM), np.array(ls), np.array(w), names

P('\n==== I2: log sigma = alpha + beta log Mb  (expected beta=0.25, alpha=0.25 log(G a0/4) = %.3f)' % (0.25 * np.log10(c.G * c.A0 / 4)))
rng = np.random.default_rng(1)
for cf in CFGS:
    for co in (False, True):
        lM, ls, w, nm = sigfit(cf, co)
        b, a = np.polyfit(lM, ls, 1)
        from scipy.stats import theilslopes
        bts = theilslopes(ls, lM)[0]
        bs = []
        for _ in range(2000):
            i = rng.integers(0, len(lM), len(lM)); bs.append(np.polyfit(lM[i], ls[i], 1)[0])
        # orthogonal (bisector-free) fit: total least squares
        X = np.vstack([lM - lM.mean(), ls - ls.mean()]); ev, evec = np.linalg.eigh(X @ X.T)
        bt = evec[1, 1] / evec[0, 1]
        # inverse fit (log Mb on log sigma), slope inverted
        bi = 1 / np.polyfit(ls, lM, 1)[0]
        pred = 0.25 * np.log10(c.G * c.A0 / 4 * 10 ** lM)
        off = ls - pred
        resid = ls - (a + b * lM)
        # normalisation at fixed slope 1/4
        P('  %-28s %-12s N=%3d  OLS beta=%.3f+-%.3f (Theil-Sen %.3f, orth %.3f, inverse %.3f)  alpha=%.3f  scatter=%.3f dex ; offset from TF sigma: median %+.3f mean %+.3f sd %.3f'
          % (CFGNAME[cf], 'constrained' if co else 'all', len(lM), b, np.std(bs), bts, bt, bi, a, resid.std(), np.median(off), off.mean(), off.std()))
        if co and cf == (False, 0.0):
            for lo_, hi_ in [(6, 9), (9, 10), (10, 10.5), (10.5, 12)]:
                s = (lM >= lo_) & (lM < hi_)
                if s.any(): P('      log Mb in [%g,%g): n=%d median offset %+.3f' % (lo_, hi_, s.sum(), np.median(off[s])))

# ---------------------------------------------------------------- subgroups
for cf in [(False, 0.0), (True, 0.0)]:
    P('\n==== subgroups, config', CFGNAME[cf])
    T = resid_tables(cf)
    for m in MODELS: T[m] = (T[m][0], T[m][1], None, T[m][2])
    tr_names = []
    for r in runs:
        Mb = r[cf]['L']['Mb']; rM = np.sqrt(c.G * Mb / c.A0); x = r['gal']['r'] / rM
        if ((x >= 1) & (x <= 3)).any(): tr_names.append(r['gal']['name'])
    for key in ['bulge', 'dwarf', 'LSB', 'HSB']:
        sel = [r for r in runs if flags(r['gal'], r[cf]['L']['Mb'])[key]]
        selnames = set(r['gal']['name'] for r in sel)
        cn = {m: np.array([r[cf][m]['chi2nu'] for r in sel]) for m in MODELS}
        dI1 = np.array([r[cf]['I1']['BIC'] - r[cf]['L']['BIC'] for r in sel])
        dI2 = np.array([r[cf]['I2']['BIC'] - r[cf]['L']['BIC'] for r in sel])
        trs = '  '.join('%s=%+.3f' % (m, np.median([v for k, v in T[m][3].items() if k in selnames])) for m in MODELS)
        P('  %-6s n=%3d med chi2nu: %s | I1 vs L: I1 wins %d, L wins %d | I2 vs L: I2 %d, L %d | transition resid: %s'
          % (key, len(sel), ' '.join('%s=%.2f' % (m, np.nanmedian(cn[m])) for m in MODELS),
             (dI1 < -6).sum(), (dI1 > 6).sum(), (dI2 < -6).sum(), (dI2 > 6).sum(), trs))

# ---------------------------------------------------------------- boundary hits / optimiser sanity
P('\n==== sanity')
for cf in CFGS:
    I1lo = sum(r[cf]['I1']['rho0'] <= 1.01e2 for r in runs); I1hi = sum(r[cf]['I1']['rho0'] >= 0.99e12 for r in runs)
    I2s = sum((r[cf]['I2']['sig'] <= 5.05) or (r[cf]['I2']['sig'] >= 495) for r in runs)
    I2lo = sum(r[cf]['I2']['rho0'] <= 1.01e2 for r in runs)
    P('  %-28s I1 rho0 at lower bound %d, upper %d ; I2 sigma at bound %d ; I2 rho0 at lower bound %d' % (CFGNAME[cf], I1lo, I1hi, I2s, I2lo))
for fl in (0.0, 0.05):
    bad = {m: sum(r[(True, fl)][m]['chi2'] > r[(False, fl)][m]['chi2'] + 1e-6 for r in runs) for m in MODELS}
    P('  V2 worse than fixed-Y (optimiser failure count), floor %.2f:' % fl, bad)
    bad = sum(r[(False, fl)]['I2']['chi2'] > r[(False, fl)]['I1']['chi2'] + 1e-6 for r in runs)
    P('  I2 worse than I1 (nested, should be 0), floor %.2f: %d' % (fl, bad))

# ---------------------------------------------------------------- csv
import csv
with open(D + 'v1118_fits.csv', 'w', newline='') as fh:
    wr = csv.writer(fh)
    hdr = ['galaxy', 'N', 'Q', 'Inc', 'T', 'Vflat', 'SBdisk', 'Ldisk_1e9', 'Lbul_1e9', 'Mgas_1e9', 'Mb_fixedY', 'rM_kpc', 'rlast_over_rM', 'bulge', 'dwarf', 'LSB']
    for cf, tag in [((False, 0.0), 'fix'), ((False, 0.05), 'fixfl'), ((True, 0.0), 'V2'), ((True, 0.05), 'V2fl')]:
        for m in MODELS: hdr += ['chi2nu_%s_%s' % (m, tag), 'BIC_%s_%s' % (m, tag)]
        hdr += ['I1_rho0_%s' % tag, 'I1_sig_%s' % tag, 'I2_rho0_%s' % tag, 'I2_sig_%s' % tag, 'NFW_rhos_%s' % tag, 'NFW_rs_%s' % tag]
        if cf[0]: hdr += ['Yd_%s_%s' % (m, tag) for m in MODELS] + ['Yb_%s_%s' % (m, tag) for m in MODELS]
    wr.writerow(hdr)
    for r in runs:
        g = r['gal']; Mb = r[(False, 0.0)]['L']['Mb']; rM = np.sqrt(c.G * Mb / c.A0); fl = flags(g, Mb)
        row = [g['name'], len(g['r']), g['Q'], g['Inc'], g['T'], g['Vflat'], g['SBdisk'], '%.4g' % (g['Ldisk'] / 1e9), '%.4g' % (g['Lbul'] / 1e9), '%.4g' % (g['Mgas'] / 1e9), '%.4g' % Mb, '%.3f' % rM, '%.3f' % (g['r'][-1] / rM), int(fl['bulge']), int(fl['dwarf']), int(fl['LSB'])]
        for cf in CFGS:
            for m in MODELS: row += ['%.4g' % r[cf][m]['chi2nu'], '%.2f' % r[cf][m]['BIC']]
            row += ['%.4g' % r[cf]['I1']['rho0'], '%.2f' % r[cf]['I1']['sig'], '%.4g' % r[cf]['I2']['rho0'], '%.2f' % r[cf]['I2']['sig'], '%.4g' % r[cf]['NFW']['rhos'], '%.4g' % r[cf]['NFW']['rs']]
            if cf[0]: row += ['%.3f' % r[cf][m]['Yd'] for m in MODELS] + ['%.3f' % r[cf][m]['Yb'] for m in MODELS]
        wr.writerow(row)
P('\ncsv written:', D + 'v1118_fits.csv')

# ---------------------------------------------------------------- does the data follow the I1-L "bump" in the transition?
P('\n==== transition bump test: per galaxy, mean over r in [rM,3rM] of x=ln(V_I1/V_L) (predicted bump) and y=ln(Vobs/V_L)')
for cf in [(False, 0.0), (True, 0.0)]:
    xs, ys = [], []
    for r in runs:
        g = r['gal']; Mb = r[cf]['L']['Mb']; rM = np.sqrt(c.G * Mb / c.A0); x = g['r'] / rM
        s = (x >= 1) & (x <= 3) & (r[cf]['L']['Vmod'] > 0)
        if s.sum() == 0: continue
        xs.append(np.mean(np.log(r[cf]['I1']['Vmod'][s] / r[cf]['L']['Vmod'][s])))
        ys.append(np.mean(np.log(g['V'][s] / r[cf]['L']['Vmod'][s])))
    xs, ys = np.array(xs), np.array(ys)
    b = np.polyfit(xs, ys, 1)
    from scipy.stats import theilslopes, spearmanr
    P('  %-24s N=%d median x=%+.3f median |x|=%.3f ; median y=%+.3f ; OLS slope y on x=%.2f (Theil-Sen %.2f), Spearman %.2f'
      % (CFGNAME[cf], len(xs), np.median(xs), np.median(abs(xs)), np.median(ys), b[0], theilslopes(ys, xs)[0], spearmanr(xs, ys)[0]))
    P('     fraction |x|>0.05: %.2f ; |x|>0.10: %.2f' % (np.mean(abs(xs) > 0.05), np.mean(abs(xs) > 0.10)))
out.close()
