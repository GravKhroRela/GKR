"""Dossier 1118 (V), amendment A1: models P2 (rho0, sigma free) and P1 (sigma^2 = ((1-eta)/2) sqrt(G Mb a0)).
Configs: eta=0 and eta=0.5, Upsilon fixed (errV and 5% floor); eta=0 also V2 (errV). -> fitsP/<galaxy>.pkl"""
import sys, os, pickle, time
sys.path.insert(0, '/home/claude/gkr/dossier_1118/V')
import numpy as np
import v1118_core as c
from v1118_fit import YD0, YB0, PRIOR_DEX, LNRHO, LNSIG, DUPS
OUT = '/home/claude/gkr/dossier_1118/V/fitsP/'
BIG = 1e12

def fit_cfg(g, S, ups_free, floor, eta, seedP=None):
    r, V = g['r'], g['V']
    err = np.sqrt(g['e'] ** 2 + (floor * V) ** 2)
    s = lambda x: x * np.abs(x)
    V2g, V2d, V2b = s(g['Vg']), s(g['Vd']), s(g['Vb'])
    nU = (1 + int(g['hasbul'])) if ups_free else 0
    def ups(P):
        n = P.shape[0]
        if nU == 0: return np.full(n, YD0), np.full(n, YB0), np.zeros(n)
        Yd = YD0 * 10 ** P[:, 0]
        Yb = YB0 * 10 ** P[:, 1] if nU == 2 else np.full(n, YB0)
        pr = (P[:, 0] / PRIOR_DEX) ** 2 + ((P[:, 1] / PRIOR_DEX) ** 2 if nU == 2 else 0)
        return Yd, Yb, pr
    def model(name, P):
        Yd, Yb, pr = ups(P)
        Vb2 = V2g[:, None] + Yd[None] * V2d[:, None] + Yb[None] * V2b[:, None]
        rho0 = np.exp(P[:, nU])
        Mb = Yd * g['Ldisk'] + Yb * g['Lbul'] + g['Mgas']
        sig2 = np.exp(2 * P[:, nU + 1]) if name == 'P2' else (1 - eta) / 2 * np.sqrt(c.G * Mb * c.A0)
        Mc, ok = S.Mc(rho0, sig2, Yd, Yb, eta=eta)
        Vm = np.sqrt(np.clip(Vb2 + c.G * Mc / r[:, None], 0, None))
        return Vm, pr, ok, Mb, sig2
    def obj(name):
        def f(P):
            Vm, pr, ok, _, _ = model(name, P)
            ch = np.sum(((Vm - V[:, None]) / err[:, None]) ** 2, axis=0) + pr
            return np.where(ok, ch, BIG)
        return f
    res = {}
    for name, grids in (('P1', [LNRHO]), ('P2', [LNRHO, LNSIG])):
        allg = [DUPS] * nU + grids
        seeds = []
        if seedP is not None: seeds = [np.concatenate([np.zeros(nU), seedP[name]])]
        P, fv, _ = c.zoom_min(obj(name), allg, nstart=3, K=5 if len(allg) <= 3 else 4, seeds=seeds)
        P = np.atleast_2d(P)
        Vm, pr, ok, Mb, sig2 = model(name, P)
        k = len(grids); N = len(r)
        res[name] = dict(chi2=float(fv), k=k, N=N, chi2nu=float(fv) / (N - k) if N > k else np.nan,
                         BIC=float(fv) + (k + nU) * np.log(N), Vmod=Vm[:, 0], P=P[0, nU:], valid=bool(ok[0]),
                         Mb=float(Mb[0]), sig=float(np.sqrt(sig2[0])), rho0=float(np.exp(P[0, nU])),
                         sigBTF=float(np.sqrt((1 - eta) / 2 * np.sqrt(c.G * Mb[0] * c.A0))))
    return res

def fit_galaxy(g):
    fn = OUT + g['name'] + '.pkl'
    if os.path.exists(fn): return g['name'], 'skip'
    t = time.time()
    S = c.PSolver(g, hmax=0.03)
    out = dict(gal=g)
    for eta in (0.0, 0.5):
        for floor in (0.0, 0.05):
            out[(False, floor, eta)] = fit_cfg(g, S, False, floor, eta)
    fx = out[(False, 0.0, 0.0)]
    out[(True, 0.0, 0.0)] = fit_cfg(g, S, True, 0.0, 0.0, seedP={k: fx[k]['P'] for k in fx})
    pickle.dump(out, open(fn, 'wb'))
    return g['name'], time.time() - t

if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    gal = c.load_sample()
    only = sys.argv[2:]
    if only: gal = [g for g in gal if g['name'] in only]
    npr = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    if npr > 1:
        from multiprocessing import Pool
        with Pool(npr) as p:
            for nm, tt in p.imap_unordered(fit_galaxy, gal): print(nm, tt, flush=True)
    else:
        for g in gal: print(*fit_galaxy(g), flush=True)
