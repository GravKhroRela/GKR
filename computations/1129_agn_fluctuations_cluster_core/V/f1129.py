"""Dossier 1129, verifier V: measure final charge profiles of the shell runs.
usage: python3 -I f1129.py runs/*.npz  (prints a markdown table, writes out_fits.txt)"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from m1129 import Halo, bcg, Hern, fit_gnfw_beta, fit_cnfw_rcore, slope_fit

EDGES = np.logspace(np.log10(1.0), np.log10(140.0), 31)
RC = np.sqrt(EDGES[1:] * EDGES[:-1])
VOL = 4 / 3 * np.pi * (EDGES[1:] ** 3 - EDGES[:-1] ** 3)


def profile(d):
    m = d['m']; S = d['stack_r']
    w = np.zeros(len(RC)); w2 = np.zeros(len(RC))
    for rr in S:
        idx = np.digitize(rr, EDGES) - 1
        ok = (idx >= 0) & (idx < len(RC))
        w += np.bincount(idx[ok], m[ok], len(RC))
        w2 += np.bincount(idx[ok], m[ok] ** 2, len(RC))
    rho_live = w / len(S) / VOL
    neff = np.where(w2 > 0, w ** 2 / np.maximum(w2, 1e-300), 0) / len(S)  # per-snapshot effective count
    lr = np.log(d['rgk']); Ms = d['Mstat']
    Mst = np.interp(np.log(EDGES), lr, Ms)
    rho_st = np.diff(Mst) / VOL
    rho = rho_live + rho_st
    frac_live = rho_live / rho
    # relative error: live Poisson (single snapshot count is the conservative choice)
    err = frac_live / np.sqrt(np.maximum(neff, 1))
    return rho, err, frac_live, neff


def measure(path):
    d = np.load(path)
    M200 = float(d['M200']); h = Halo(M200)
    rho, err, fl, neff = profile(d)
    sel = (RC >= 3) & (RC <= 100)
    wts = 1 / np.maximum(err[sel], 0.02)
    beta = fit_gnfw_beta(RC[sel], rho[sel], h.rs, wts)
    rcore = fit_cnfw_rcore(RC[sel], rho[sel], h.rs, wts)
    b = bcg(); gas = Hern(float(d['Mg_mean']), 5.0)
    s2 = (RC >= 0.003 * h.r200) & (RC <= 0.03 * h.r200)
    rtot = rho + b.rho(RC) + gas.rho(RC)
    gtot = slope_fit(RC[s2], rtot[s2], 1 / np.maximum(err[s2] * rho[s2] / rtot[s2], 0.02))
    loc = slope_fit(RC[(RC >= 5) & (RC <= 20)], rho[(RC >= 5) & (RC <= 20)])
    # analytic references (exact NFW charge)
    rho_a = h.rho(RC)
    beta_a = fit_gnfw_beta(RC[sel], rho_a[sel], h.rs, wts)
    gtot_a = slope_fit(RC[s2], (rho_a + b.rho(RC) + gas.rho(RC))[s2])
    ratio10 = np.interp(np.log(10.0), np.log(RC), rho / rho_a)
    Mfin = d['snaps_M'][-1]; rg = d['rgrid']
    RR = np.array([2.0, 3.0, 5.0, 10.0, 20.0])
    Mst = np.array([[np.sum(d['m'][rr < R]) for R in RR] for rr in d['stack_r']]).mean(0)
    Mst += np.interp(np.log(RR), np.log(d['rgk']), d['Mstat'])
    return dict(path=os.path.basename(path), seed=int(d['seed']), M200=M200, Mg=float(d['Mg']), tret=float(d['tret']),
                beta=beta, rcore=rcore, gtot=gtot, loc=loc, beta_a=beta_a, gtot_a=gtot_a,
                rho10=ratio10, M5=Mfin[rg == 5][0] / h.M(5.0), M14=Mfin[rg == 14][0] / h.M(14.0),
                Mst=Mst, n3=neff[np.argmin(abs(RC - 3.2))], prof=(rho / rho_a))


def main():
    rows = [measure(p) for p in sys.argv[1:]]
    ctl = {(r['M200'], r['Mg'], r['seed']): r for r in rows if r['tret'] == 0}
    out = ['| run | beta gNFW | dbeta vs ctl | r_core [kpc] | log r_core | gamma_tot | dgamma vs ctl | local slope 5-20 | rho/rho_NFW at 10 kpc | M(<5)/M_NFW | M(<14)/M_NFW |',
           '|---|---|---|---|---|---|---|---|---|---|---|']
    for r in rows:
        c = ctl.get((r['M200'], r['Mg'], r['seed']))
        db = r['beta'] - c['beta'] if c else np.nan
        dg = r['gtot'] - c['gtot'] if c else np.nan
        out.append('| %s | %.3f | %+.3f | %.2f | %.2f | %.3f | %+.3f | %.3f | %.3f | %.3f | %.3f |' % (
            r['path'], r['beta'], db, r['rcore'], np.log10(r['rcore']), r['gtot'], dg, r['loc'], r['rho10'],
            r['M5'], r['M14']))
    out.append('')
    out.append('Stacked enclosed charge mass relative to the control of the same seed, r = 2, 3, 5, 10, 20 kpc:')
    for r in rows:
        c = ctl.get((r['M200'], r['Mg'], r['seed']))
        if c is not None and r['tret'] != 0:
            out.append('  %-30s %s' % (r['path'], ' '.join('%.3f' % x for x in r['Mst'] / c['Mst'])))
    out.append('')
    out.append('Analytic references (exact NFW charge): ' + '; '.join(
        sorted({'M200=%.0e Mg=%.0e: beta=%.3f gamma_tot=%.3f' % (r['M200'], r['Mg'] if r['tret'] == 0 else -1, r['beta_a'], r['gtot_a'])
                for r in rows if r['tret'] == 0})))
    out.append('Effective live-shell count per snapshot in the 3.2 kpc bin: ' + ', '.join('%s %.0f' % (r['path'], r['n3']) for r in rows[:3]))
    out.append('')
    out.append('rho/rho_NFW profile (bin centres %s):' % ' '.join('%.1f' % x for x in RC[::3]))
    for r in rows:
        out.append('  %-22s %s' % (r['path'], ' '.join('%.2f' % x for x in r['prof'][::3])))
    txt = '\n'.join(out)
    print(txt)
    return rows, txt


if __name__ == '__main__':
    main()
