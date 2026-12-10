"""Dossier 1118 (V), amendment A1: statistics for P1/P2 (after edge treatment) -> out_v1118_A1.txt, v1118_fits_A1.csv"""
import sys, glob, pickle, csv
sys.path.insert(0, '/home/claude/gkr/dossier_1118/V')
import numpy as np
from scipy.stats import theilslopes
import v1118_core as c
D = '/home/claude/gkr/dossier_1118/V/'
names = sorted(f.split('/')[-1][:-4] for f in glob.glob(D + 'fitsP/*.pkl'))
RP = {n: pickle.load(open(D + 'fitsP/%s.pkl' % n, 'rb')) for n in names}
RB = {n: pickle.load(open(D + 'fits/%s.pkl' % n, 'rb')) for n in names}
CFGS = [(False, 0.0, 0.0), (False, 0.05, 0.0), (True, 0.0, 0.0), (False, 0.0, 0.5), (False, 0.05, 0.5)]
CN = lambda cf: '%s, %s, eta=%.1f' % ('V2 (Y libres)' if cf[0] else 'Y fixes', 'plancher 5%' if cf[1] else 'errV', cf[2])
out = open(D + 'out_v1118_A1.txt', 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n')
missing = [n for n in names if ('edge', CFGS[0]) not in RP[n]]
P('N galaxies with A1 fits = %d ; without edge treatment = %d' % (len(names), len(missing)))
def get(n, cf, m):
    if m in ('P1', 'P2'):
        return RP[n][('edge', cf)][m] if ('edge', cf) in RP[n] else RP[n][cf][m]
    return RB[n][(cf[0], cf[1])][m]
for cf in CFGS:
    sub = [n for n in names if cf in RP[n]]
    P('\n==== A1 config:', CN(cf), '(N=%d galaxies)' % len(sub))
    M = ['L', 'I1', 'I2', 'P1', 'P2']
    cn = {m: np.array([get(n, cf, m)['chi2nu'] for n in sub]) for m in M}
    P('  median chi2_nu: ' + '  '.join('%s=%.2f' % (m, np.nanmedian(cn[m])) for m in M) + '   (L, I1, I2: same Upsilon/errors, eta-independent)')
    bic = {m: np.array([get(n, cf, m)['BIC'] for n in sub]) for m in M}
    for a, b in [('P1', 'L'), ('P2', 'L'), ('P1', 'I1'), ('P2', 'I2'), ('P1', 'P2')]:
        d = bic[a] - bic[b]
        P('  dBIC(%s-%s): sum %+.0f, median %+.1f ; %s better %d ; %s better %d ; undecided %d' % (a, b, d.sum(), np.median(d), a, (d < -6).sum(), b, (d > 6).sum(), (abs(d) <= 6).sum()))
    s2 = np.array([get(n, cf, 'P2')['sig'] for n in sub]); sb = np.array([get(n, cf, 'P2')['sigBTF'] for n in sub])
    Mb = np.array([get(n, cf, 'P2')['Mb'] for n in sub])
    lr = np.log10(s2 / sb)
    inb = (s2 > 5.05) & (s2 < 495)
    for lab, sel in (('all', np.ones(len(lr), bool)), ('sigma not at grid bound', inb)):
        x, y = np.log10(Mb[sel]), np.log10(s2[sel])
        P('  log(sigma_P2/sigma_BTF) [%s, n=%d]: median %+.3f, median|.| %.3f, sd %.3f, 1.48MAD %.3f ; slope log sigma vs log Mb: OLS %.3f, Theil-Sen %.3f'
          % (lab, sel.sum(), np.median(lr[sel]), np.median(abs(lr[sel])), lr[sel].std(), 1.4826 * np.median(abs(lr[sel] - np.median(lr[sel]))), np.polyfit(x, y, 1)[0], theilslopes(y, x)[0]))
    dchi = np.array([get(n, cf, 'P1')['chi2'] - get(n, cf, 'P2')['chi2'] for n in sub])
    P('  fraction compatible with sigma_BTF (chi2(P1)-chi2(P2) < 4): %.2f (%d/%d)' % (np.mean(dchi < 4), (dchi < 4).sum(), len(dchi)))
    if ('edge', cf) in RP[sub[0]]:
        for m in ('P1', 'P2'):
            E = [RP[n][('edge', cf)][m] for n in sub if ('edge', cf) in RP[n]]
            P('  %s: best at the edge rho0->rho0_c: %d (t<1e-3: %d) ; grid optimum inadmissible on extended grid: %d ; improvement over grid: median %.2g, max %.3g ; runaway exists below 1e14: %d/%d'
              % (m, sum(e['src'] == 'edge' for e in E), sum((e['src'] == 'edge') and e['t'] < 1e-3 for e in E), sum(not e['stored_ok_ext'] for e in E),
                 np.median([-e['dchi2_vs_grid'] for e in E]), max(-e['dchi2_vs_grid'] for e in E), sum(e['runaway_exists'] for e in E), len(E)))
    # RAR scatter and transition
    line = []
    for m in M:
        dd = []
        for n in sub:
            g = RB[n]['gal']; Vm = get(n, cf, m)['Vmod']; sel = (Vm > 0) & np.isfinite(Vm)
            dd.append(2 * np.log10(g['V'][sel] / Vm[sel]))
        dd = np.concatenate(dd); line.append('%s sd=%.3f' % (m, dd.std()))
    P('  RAR scatter (all points): ' + ', '.join(line))
    tr = {m: [] for m in M}
    for n in sub:
        g = RB[n]['gal']
        for m in M:
            f = get(n, cf, m); rM = np.sqrt(c.G * f['Mb'] / c.A0) if 'Mb' in f else None
            x = g['r'] / rM; s = (x >= 1) & (x <= 3) & (f['Vmod'] > 0)
            if s.any(): tr[m].append(np.mean(np.log(f['Vmod'][s] / g['V'][s])))
    P('  transition [rM,3rM] median residual: ' + '  '.join('%s=%+.3f' % (m, np.median(tr[m])) for m in M))
    # subgroups
    for key, fn in (('bulge', lambda g: g['hasbul'] and g['Lbul'] > 0.1 * (g['Lbul'] + g['Ldisk'])), ('dwarf', lambda g: get(g['name'], cf, 'L')['Mb'] < 1e9), ('LSB', lambda g: g['SBdisk'] < 100)):
        sel = [n for n in sub if fn(RB[n]['gal'])]
        P('  %-6s n=%d med chi2nu ' % (key, len(sel)) + ' '.join('%s=%.2f' % (m, np.nanmedian([get(n, cf, m)['chi2nu'] for n in sel])) for m in M)
          + ' ; med log(sigP2/sigBTF) %+.3f' % np.median([np.log10(get(n, cf, 'P2')['sig'] / get(n, cf, 'P2')['sigBTF']) for n in sel]))
with open(D + 'v1118_fits_A1.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    hdr = ['galaxy']
    for cf in CFGS:
        t = '%s_%s_eta%.1f' % ('V2' if cf[0] else 'fix', 'fl' if cf[1] else 'err', cf[2])
        hdr += [h + '_' + t for h in ('chi2nu_P1', 'BIC_P1', 'rho0_P1', 'edge_P1', 'chi2nu_P2', 'BIC_P2', 'rho0_P2', 'sig_P2', 'sigBTF', 'edge_P2')]
    w.writerow(hdr)
    for n in names:
        row = [n]
        for cf in CFGS:
            if cf not in RP[n]:
                row += [''] * 10; continue
            a, b = get(n, cf, 'P1'), get(n, cf, 'P2')
            row += ['%.4g' % a['chi2nu'], '%.2f' % a['BIC'], '%.4g' % a['rho0'], a.get('src', 'grid'), '%.4g' % b['chi2nu'], '%.2f' % b['BIC'], '%.4g' % b['rho0'], '%.2f' % b['sig'], '%.2f' % b['sigBTF'], b.get('src', 'grid')]
        w.writerow(row)
P('\ncsv:', D + 'v1118_fits_A1.csv')
out.close()
