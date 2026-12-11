"""Dossier 1137 (V): measurements on snapshots.
beta: gNFW inner slope fitted to the binned charge density on 3-100 kpc with r_s fixed (NFW r_s);
beta_loc: power-law slope fitted on 5-20 kpc bins; log r_core: cored NFW fit (3-100 kpc);
gamma_tot: power-law slope of charge + final BCG (Hernquist M*, R_e) on 0.003-0.03 R200.
Charge = host particles (type 0) + stripped satellite charge (type 1) + charge still bound to
satellites (Monte-Carlo sampled from the truncated tables, centred on each satellite).
"""
import sys
import os
import json
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, '.')
from setup import sat_tables, RTAB, re_shen, TU
from model1130 import Hernquist

EDGES = np.logspace(0, np.log10(400), 46)
RC = np.sqrt(EDGES[1:] * EDGES[:-1])
VOL = 4 / 3 * np.pi * (EDGES[1:] ** 3 - EDGES[:-1] ** 3)


def read_snap(fn):
    d = np.fromfile(fn, dtype=np.float64)
    N = int(d[0]); t = d[1]; o = 2
    x = d[o:o + 3 * N].reshape(N, 3); o += 3 * N
    v = d[o:o + 3 * N].reshape(N, 3); o += 3 * N
    m = d[o:o + N]; o += N
    ty = d[o:o + N]; o += N
    ns = int(d[o]); o += 1
    sats = d[o:o + 8 * ns].reshape(ns, 8) if ns else np.zeros((0, 8))
    return dict(N=N, t=t * TU, x=x, v=v, m=m, ty=ty, sats=sats)


def bound_charge_points(meta, sats, nper=40000, seed=3):
    """MC points (positions, masses) of charge and stars still bound to satellites."""
    rng = np.random.default_rng(seed)
    out = {'ch': [], 'st': []}
    kind = meta['p']['kind']
    for row, sm in zip(sats, meta['sats']):
        if row[0] < 0.5:
            continue
        Mst, Mch = sat_tables(sm['M'], kind)
        c = row[1:4]; rt = row[4]
        for key, T, Mb in (('ch', Mch, row[6]), ('st', Mst, row[5])):
            if Mb <= 0:
                continue
            k = RTAB <= rt
            rr = np.concatenate([[0], RTAB[k], [rt]])
            MM = np.concatenate([[0], T[k], [np.interp(rt, RTAB, T)]])
            u = rng.random(nper) * MM[-1]
            r = np.interp(u, MM, rr)
            z = rng.uniform(-1, 1, nper); ph = rng.uniform(0, 2 * np.pi, nper); s = np.sqrt(1 - z * z)
            p = c + r[:, None] * np.stack([s * np.cos(ph), s * np.sin(ph), z], 1)
            out[key].append((p, np.full(nper, MM[-1] / nper)))
    return out


def profile(r, m):
    h, _ = np.histogram(r, EDGES, weights=m)
    h2, _ = np.histogram(r, EDGES, weights=m * m)
    neff = np.where(h2 > 0, h ** 2 / np.maximum(h2, 1e-300), 0)
    return h / VOL, neff


def fit_gnfw(rho, neff, rs, r1=3.0, r2=100.0):
    k = (RC > r1) & (RC < r2) & (rho > 0)
    x = RC[k] / rs; y = np.log(rho[k]); w = np.sqrt(neff[k])
    def res(p):
        return w * (p[0] - p[1] * np.log(x) + (p[1] - 3) * np.log1p(x) - y)
    best = None
    for b0 in (0.0, 0.5, 1.0, 1.8):
        s = least_squares(res, [y.mean(), b0], bounds=([-60, -3.0], [80, 2.99]))
        if best is None or s.cost < best.cost:
            best = s
    J = best.jac; cov = np.linalg.pinv(J.T @ J) * (2 * best.cost / max(1, k.sum() - 2))
    return best.x[1], np.sqrt(cov[1, 1])


def fit_cnfw(rho, neff, rs, r1=3.0, r2=100.0):
    k = (RC > r1) & (RC < r2) & (rho > 0)
    r = RC[k]; y = np.log(rho[k]); w = np.sqrt(neff[k])
    def res(p):
        return w * (p[0] - np.log(np.exp(p[1]) + r) - 2 * np.log(rs + r) - y)
    best = None
    for l0 in (-2.0, 1.0, 3.0, 5.0):
        s = least_squares(res, [y.mean() + 15, l0], bounds=([-80, np.log(1e-3)], [120, np.log(1e5)]))
        if best is None or s.cost < best.cost:
            best = s
    return np.log10(np.exp(best.x[1]))


def fit_pl(rho, neff, r1, r2):
    k = (RC > r1) & (RC < r2) & (rho > 0)
    w = np.sqrt(neff[k])
    p = np.polyfit(np.log(RC[k]), np.log(rho[k]), 1, w=w)
    return -p[0]


def measure(run, isnap, Ms=None, Re=None):
    meta = json.load(open(os.path.join(run, 'meta.json')))
    S = read_snap(os.path.join(run, f'out_snap{isnap:02d}.bin'))
    rs, r200 = meta['rs'], meta['r200']
    Ms = meta['p']['Ms'] if Ms is None else Ms
    Re = meta['p']['Re'] if Re is None else Re
    r = np.linalg.norm(S['x'], axis=1)
    ch = S['ty'] < 1.5
    rr, mm = [r[ch]], [S['m'][ch]]
    rst, mst = [r[S['ty'] > 1.5]], [S['m'][S['ty'] > 1.5]]
    if len(S['sats']) and meta['p']['kind'] != 'nosat':
        b = bound_charge_points(meta, S['sats'])
        for p, w in b['ch']:
            rr.append(np.linalg.norm(p, axis=1)); mm.append(w)
        for p, w in b['st']:
            rst.append(np.linalg.norm(p, axis=1)); mst.append(w)
    rr = np.concatenate(rr); mm = np.concatenate(mm)
    rho, neff = profile(rr, mm)
    beta, ebeta = fit_gnfw(rho, neff, rs)
    bloc = fit_pl(rho, neff, 5, 20)
    lrc = fit_cnfw(rho, neff, rs)
    bcg = Hernquist(Ms, Re)
    rho_t = rho + bcg.rho(RC)
    gtot = fit_pl(rho_t, neff, 0.003 * r200, 0.03 * r200)
    # simulated stars: seed (analytic) + stripped stars + bound satellite stars
    rst = np.concatenate(rst); mst = np.concatenate(mst)
    seed = Hernquist(meta['Mseed'], re_shen(meta['Mseed']))
    rho_s, _ = profile(rst, mst)
    rho_sim = rho + seed.rho(RC) + rho_s
    gsim = fit_pl(rho_sim, neff, 0.003 * r200, 0.03 * r200)
    Mst20 = seed.M(20.0) + mst[rst < 20].sum()
    Mst_acc_tot = mst.sum()
    Mst_acc20 = mst[rst < 20].sum()
    Mch10 = mm[rr < 10].sum()
    return dict(t=S['t'], beta=beta, ebeta=ebeta, beta_loc=bloc, logrc=lrc, gtot=gtot,
                gtot_simstars=gsim, Mch10=Mch10, Mstacc=Mst_acc_tot, Mstacc20=Mst_acc20, Mstar20=Mst20,
                rho=rho.tolist())


if __name__ == '__main__':
    run = sys.argv[1]
    for i in range(4):
        fn = os.path.join(run, f'out_snap{i:02d}.bin')
        if os.path.exists(fn):
            d = measure(run, i)
            d.pop('rho')
            print(run, i, {k: (round(v, 4) if abs(v) < 1e3 else float('%.4g' % v)) for k, v in d.items()})
