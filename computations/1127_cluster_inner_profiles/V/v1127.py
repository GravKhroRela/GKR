"""Dossier 1127, verifier V: gamma_tot and beta_charge on the protocol grid."""
import itertools
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import least_squares
from model import (NFW, Hernquist, BetaGas, contract, Profile, fit_slope,
                   mean_local_slope, FB, A0, c200_dm14, G)

MASSES = [0.4e15, 1e15, 2e15]
MSTARS = [0.7e12, 1.5e12, 3e12]
RES = [20.0, 40.0]
VARIANTS = ['none', 'gnedin', 'blumenthal']
VNAME = {'none': '(i) none', 'gnedin': '(ii) Gnedin A=0.85 w=0.8', 'blumenthal': '(iii) Blumenthal'}


def build(M200, Ms, Re, variant, gas_mode='none', rc_frac=0.1, fgas=0.12):
    """gas_mode: 'none'  -> non-BCG baryons follow the initial NFW shape in the
                            contraction and are not counted in rho_tot (protocol);
                 'beta'  -> non-BCG baryons = beta-model ICM + satellite stars
                            (NFW shape); ICM counted in rho_tot."""
    halo = NFW(M200)
    bcg = Hernquist(Ms, Re)
    gas = None
    if gas_mode == 'none':
        fdiff = FB - Ms / M200
        Mb = lambda r: bcg.M(r) + fdiff * halo.M(r)
    else:
        gas = BetaGas(halo, fgas=fgas, rc_frac=rc_frac)
        fsat = max(FB * M200 - gas.M(halo.r200) - Ms, 0.0) / M200
        Mb = lambda r: bcg.M(r) + gas.M(r) + fsat * halo.M(r)
    rf, Mc = contract(halo, Mb, variant)
    ch = Profile(rf, Mc)
    if gas is None:
        rho_tot = lambda r: ch.rho(r) + bcg.rho(r)
    else:
        rho_tot = lambda r: ch.rho(r) + bcg.rho(r) + gas.rho(r)
    return halo, bcg, gas, ch, rho_tot


def gnfw_fit(ch, r200, r1=3.0, r2=None):
    """Fit rho = rho_s (r/rs)^-b (1+r/rs)^(b-3) to the charge density
    (log residuals, log-spaced points) -- a Newman-like fitted inner slope."""
    r2 = r200 if r2 is None else r2
    r = np.logspace(np.log10(r1), np.log10(r2), 150)
    y = np.log(ch.rho(r))
    def res(p):
        lrs, lrho, b = p
        x = r / np.exp(lrs)
        return lrho - b * np.log(x) + (b - 3) * np.log1p(x) - y
    p0 = [np.log(r200 / 4), y[75], 1.0]
    sol = least_squares(res, p0, bounds=([np.log(10), -50, 0.0], [np.log(5 * r200), 50, 2.5]))
    return sol.x[2], np.exp(sol.x[0]), np.sqrt(np.mean(sol.fun ** 2))


def main():
    out = []
    P = lambda s='': (print(s), out.append(s))
    P('# V1127 output')
    P('Cosmology: h=0.7, Om=0.30, OL=0.70, z=0.25, fb=0.156, a0=%.4g (km/s)^2/kpc' % A0)
    P()
    P('## Halos (DM14 c200 at z=0.25)')
    P('| M200 | c200 | r200 [kpc] | rs [kpc] | R500 [kpc] | M500 | 0.003 r200 | 0.03 r200 |')
    P('|---|---|---|---|---|---|---|---|')
    for M in MASSES:
        hh = NFW(M)
        R5 = hh.rDelta(500)
        P('| %.1e | %.3f | %.0f | %.0f | %.0f | %.2e | %.1f | %.1f |' % (M, hh.c, hh.r200, hh.rs, R5, hh.M(R5), 0.003 * hh.r200, 0.03 * hh.r200))
    P()

    rows = []
    for M, Ms, Re, v in itertools.product(MASSES, MSTARS, RES, VARIANTS):
        halo, bcg, gas, ch, rt = build(M, Ms, Re, v)
        r1, r2 = 0.003 * halo.r200, 0.03 * halo.r200
        g = fit_slope(rt, r1, r2)
        b = mean_local_slope(ch.rho, 5.0, 20.0)
        bfit, rsfit, rms = gnfw_fit(ch, halo.r200)
        gch = fit_slope(ch.rho, r1, r2)
        # field of the charge alone at 1, 10, 100 kpc and radius where it falls to a0
        rr = np.logspace(-1, np.log10(3 * halo.r200), 2000)
        gc = G * ch.M(rr) / rr ** 2
        r_a0 = rr[np.where(gc > A0)[0].max()] if np.any(gc > A0) else 0.0
        gmin_in = gc[rr < 100].min() / A0
        # BCG/charge share of total mass within the fit range
        fst = bcg.M(r2) / (bcg.M(r2) + ch.M(r2))
        rows.append(dict(M=M, Ms=Ms, Re=Re, v=v, g=g, b=b, bfit=bfit, rsfit=rsfit, rms=rms,
                         gch=gch, r_a0=r_a0, gmin=gmin_in, fst=fst,
                         rho10=ch.rho(10.0), rho1=ch.rho(1.0)))

    for v in VARIANTS:
        P('## Variant %s' % VNAME[v])
        P('| M200 | M* | Re | gamma_tot | beta_charge (5-20 kpc, local) | gNFW-fit beta (3 kpc-r200) | rs_fit [kpc] | gamma_charge (fit range) | M*/(M*+Mc) at 0.03 r200 |')
        P('|---|---|---|---|---|---|---|---|---|')
        for d in rows:
            if d['v'] != v:
                continue
            P('| %.1e | %.1e | %.0f | %.3f | %.3f | %.3f | %.0f | %.3f | %.2f |' % (
                d['M'], d['Ms'], d['Re'], d['g'], d['b'], d['bfit'], d['rsfit'], d['gch'], d['fst']))
        P()

    P('## Summary over the grid (18 points per variant)')
    P('| variant | gamma_tot mean | min-max | |<g>-1.16| | C1 | beta mean | min-max | |<b>-0.50| | C2 | gNFW beta mean (min-max) |')
    P('|---|---|---|---|---|---|---|---|---|---|')
    def verdict(dev, t1, t2):
        return 'OUI' if dev <= t1 else ('PARTIEL' if dev <= t2 else 'NON')
    summ = {}
    for v in VARIANTS:
        g = np.array([d['g'] for d in rows if d['v'] == v])
        b = np.array([d['b'] for d in rows if d['v'] == v])
        bf = np.array([d['bfit'] for d in rows if d['v'] == v])
        dg, db = abs(g.mean() - 1.16), abs(b.mean() - 0.50)
        summ[v] = (g, b)
        P('| %s | %.3f | %.3f-%.3f | %.3f | %s | %.3f | %.3f-%.3f | %.3f | %s | %.3f (%.3f-%.3f) |' % (
            VNAME[v], g.mean(), g.min(), g.max(), dg, verdict(dg, 0.09, 0.18),
            b.mean(), b.min(), b.max(), db, verdict(db, 0.17, 0.34), bf.mean(), bf.min(), bf.max()))
    P()
    # per-mass means for variant ii
    P('## Variant (ii): means per M200 (over the 6 BCGs)')
    P('| M200 | gamma_tot mean (min-max) | beta mean (min-max) |')
    P('|---|---|---|')
    for M in MASSES:
        g = np.array([d['g'] for d in rows if d['v'] == 'gnedin' and d['M'] == M])
        b = np.array([d['b'] for d in rows if d['v'] == 'gnedin' and d['M'] == M])
        P('| %.1e | %.3f (%.3f-%.3f) | %.3f (%.3f-%.3f) |' % (M, g.mean(), g.min(), g.max(), b.mean(), b.min(), b.max()))
    P()

    P('## Field of the charge vs a0 (premise check)')
    P('| M200 | variant | min g_charge/a0 for r<100 kpc | outer radius where g_charge = a0 [kpc] | rho_charge(1 kpc) [Msun/kpc^3] | rho_charge(10 kpc) |')
    P('|---|---|---|---|---|---|')
    for M in MASSES:
        for v in VARIANTS:
            sel = [d for d in rows if d['M'] == M and d['v'] == v]
            P('| %.1e | %s | %.1f-%.1f | %.0f-%.0f | %.2e-%.2e | %.2e-%.2e |' % (
                M, v, min(d['gmin'] for d in sel), max(d['gmin'] for d in sel),
                min(d['r_a0'] for d in sel), max(d['r_a0'] for d in sel),
                min(d['rho1'] for d in sel), max(d['rho1'] for d in sel),
                min(d['rho10'] for d in sel), max(d['rho10'] for d in sel)))
    P()

    # ---------------- gas sensitivity ----------------
    P('## ICM gas sensitivity (beta-model, beta=2/3, f_gas(R500)=0.12; gas in contraction and in rho_tot)')
    P('| variant | rc/R500 | gamma_tot mean (min-max) | Delta gamma vs no gas | beta_charge mean | M_gas/M_tot at 0.03 r200 (range) | M_gas/M_tot at 0.003 r200 |')
    P('|---|---|---|---|---|---|---|')
    for v in VARIANTS:
        g0 = summ[v][0]
        for rcf in [0.05, 0.1, 0.2]:
            gs, bs, f1, f2 = [], [], [], []
            for M, Ms, Re in itertools.product(MASSES, MSTARS, RES):
                halo, bcg, gas, ch, rt = build(M, Ms, Re, v, gas_mode='beta', rc_frac=rcf)
                r1, r2 = 0.003 * halo.r200, 0.03 * halo.r200
                gs.append(fit_slope(rt, r1, r2))
                bs.append(mean_local_slope(ch.rho, 5.0, 20.0))
                tot = lambda r: ch.M(r) + bcg.M(r) + gas.M(r)
                f1.append(gas.M(r2) / tot(r2)); f2.append(gas.M(r1) / tot(r1))
            gs = np.array(gs)
            P('| %s | %.2f | %.3f (%.3f-%.3f) | %+.3f | %.3f | %.3f-%.3f | %.4f-%.4f |' % (
                VNAME[v], rcf, gs.mean(), gs.min(), gs.max(), gs.mean() - g0.mean(), np.mean(bs),
                min(f1), max(f1), min(f2), max(f2)))
    P()

    # ---------------- other sensitivities on variant ii ----------------
    P('## Other sensitivities (variant ii unless stated; means over the 18-point grid)')
    P('| test | gamma_tot mean | beta_charge mean |')
    P('|---|---|---|')
    def grid_mean(fn):
        gs, bs = [], []
        for M, Ms, Re in itertools.product(MASSES, MSTARS, RES):
            g, b = fn(M, Ms, Re)
            gs.append(g); bs.append(b)
        return np.mean(gs), np.mean(bs)
    def gnedin_param(A, w, cfac=1.0):
        def fn(M, Ms, Re):
            halo = NFW(M, c=cfac * c200_dm14(M))
            bcg = Hernquist(Ms, Re)
            fdiff = FB - Ms / M
            Mb = lambda r: bcg.M(r) + fdiff * halo.M(r)
            rf, Mc = contract(halo, Mb, 'gnedin', A=A, w=w)
            ch = Profile(rf, Mc)
            rt = lambda r: ch.rho(r) + bcg.rho(r)
            return fit_slope(rt, 0.003 * halo.r200, 0.03 * halo.r200), mean_local_slope(ch.rho, 5, 20)
        return fn
    for lab, fn in [('Gnedin A=0.85 w=0.8 (reference)', gnedin_param(0.85, 0.8)),
                    ('Gnedin 2004 original A=0.85 w=0.8 -> same; Gnedin 2011 A=1.6 w=0.8', gnedin_param(1.6, 0.8)),
                    ('A=0.85 w=0.6', gnedin_param(0.85, 0.6)),
                    ('c200 x 1.3 (scatter +0.11 dex)', gnedin_param(0.85, 0.8, 1.3)),
                    ('c200 / 1.3', gnedin_param(0.85, 0.8, 1 / 1.3))]:
        g, b = grid_mean(fn)
        P('| %s | %.3f | %.3f |' % (lab, g, b))
    # fit as power law in enclosed-mass (lensing-like) for gamma
    def mass_slope(M, Ms, Re):
        halo, bcg, gas, ch, rt = build(M, Ms, Re, 'gnedin')
        r = np.logspace(np.log10(0.003 * halo.r200), np.log10(0.03 * halo.r200), 200)
        Mt = ch.M(r) + bcg.M(r)
        p = np.polyfit(np.log(r), np.log(Mt), 1)
        return 3 - p[0], np.nan
    g, _ = grid_mean(mass_slope)
    P('| gamma from power-law fit to M_tot(<r) instead of rho_tot | %.3f | - |' % g)
    # pure NFW charge only (no BCG, no contraction) for reference
    def pure(M, Ms, Re):
        halo = NFW(M)
        return (fit_slope(halo.rho, 0.003 * halo.r200, 0.03 * halo.r200),
                mean_local_slope(halo.rho, 5, 20))
    g, b = grid_mean(pure)
    P('| pure NFW (no BCG), reference | %.3f | %.3f |' % (g, b))
    P()

    with open('out_v1127.txt', 'w') as f:
        f.write('\n'.join(out) + '\n')


if __name__ == '__main__':
    main()
