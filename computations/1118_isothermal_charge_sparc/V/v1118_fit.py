"""Dossier 1118 (V): fit L, I1, I2, NFW to SPARC rotation curves.
Usage: python3 -I v1118_fit.py [nproc]   -> writes fits/<galaxy>.pkl"""
import sys, os, pickle, time
sys.path.insert(0, '/home/claude/gkr/dossier_1118/V')
import numpy as np
import v1118_core as c

OUT = '/home/claude/gkr/dossier_1118/V/fits/'
YD0, YB0, PRIOR_DEX = 0.5, 0.7, 0.1
LNRHO = np.log(np.logspace(2, 12, 41))        # Msun/kpc^3
LNSIG = np.log(np.logspace(np.log10(5), np.log10(500), 21))   # km/s, independent of Mb
LNRHOS = np.log(np.logspace(2, 11, 37))
LNRS = np.log(np.logspace(-1, 3, 25))
DUPS = np.linspace(-0.3, 0.3, 5)              # dex offsets of Upsilon (coarse)

def fit_config(g, S, ups_free, floor, fixed_res=None):
    r, V = g['r'], g['V']
    err = np.sqrt(g['e'] ** 2 + (floor * V) ** 2)
    s = lambda x: x * np.abs(x)
    V2g, V2d, V2b = s(g['Vg']), s(g['Vd']), s(g['Vb'])
    nU = (1 + int(g['hasbul'])) if ups_free else 0

    def ups(P):
        n = P.shape[0]
        if nU == 0:
            return np.full(n, YD0), np.full(n, YB0), np.zeros(n)
        Yd = YD0 * 10 ** P[:, 0]
        Yb = YB0 * 10 ** P[:, 1] if nU == 2 else np.full(n, YB0)
        pr = (P[:, 0] / PRIOR_DEX) ** 2 + ((P[:, 1] / PRIOR_DEX) ** 2 if nU == 2 else 0)
        return Yd, Yb, pr

    def vbar2(Yd, Yb):
        return V2g[:, None] + Yd[None, :] * V2d[:, None] + Yb[None, :] * V2b[:, None]

    def chi(Vm):
        return np.sum(((Vm - V[:, None]) / err[:, None]) ** 2, axis=0)

    def model(name, P):
        Yd, Yb, pr = ups(P)
        Vb2 = vbar2(Yd, Yb)
        Q = P[:, nU:]
        if name == 'L':
            gb = Vb2 / r[:, None]
            V2 = (gb + c.q_law(gb)) * r[:, None]
        elif name in ('I1', 'I2'):
            rho0 = np.exp(Q[:, 0])
            if name == 'I1':
                Mb = Yd * g['Ldisk'] + Yb * g['Lbul'] + g['Mgas']
                sig2 = np.sqrt(c.G * Mb * c.A0 / 4)
            else:
                sig2 = np.exp(2 * Q[:, 1])
            Mc = S.Mc(rho0, sig2, Yd, Yb)
            V2 = Vb2 + c.G * Mc / r[:, None]
        elif name == 'NFW':
            V2 = Vb2 + c.nfw_V2(r, np.exp(Q[:, 0]), np.exp(Q[:, 1]))
        return np.sqrt(np.clip(V2, 0, None)), pr

    def obj(name):
        def f(P):
            Vm, pr = model(name, P)
            return chi(Vm) + pr
        return f

    ugrids = [DUPS] * nU
    res = {}
    for name, grids in (('L', []), ('I1', [LNRHO]), ('I2', [LNRHO, LNSIG]), ('NFW', [LNRHOS, LNRS])):
        allg = ugrids + grids
        if len(allg) == 0:
            P = np.zeros((1, 0)); f = obj(name)(P)[0]
        else:
            seeds = []
            if ups_free and fixed_res is not None and grids:
                seeds = [np.concatenate([np.zeros(nU), fixed_res[name]['P']])]
            P, f, _ = c.zoom_min(obj(name), allg, nstart=3 if grids else 1, K=5 if len(allg) <= 3 else 4, seeds=seeds)
            P = np.atleast_2d(P)
        Vm, pr = model(name, P)
        Yd, Yb, _ = ups(P)
        k = len(grids)
        N = len(r)
        chi2 = float(f)
        d = dict(chi2=chi2, chi2_data=float(chi2 - pr[0]), k=k, N=N, nu=N - k,
                 chi2nu=chi2 / (N - k) if N > k else np.nan,
                 BIC=chi2 + (k + nU) * np.log(N), Vmod=Vm[:, 0], P=P[0], Yd=float(Yd[0]), Yb=float(Yb[0]),
                 Mb=float(Yd[0] * g['Ldisk'] + Yb[0] * g['Lbul'] + g['Mgas']))
        if name in ('I1', 'I2'):
            d['rho0'] = float(np.exp(P[0, nU]))
            d['sig'] = float(np.exp(P[0, nU + 1])) if name == 'I2' else float((c.G * d['Mb'] * c.A0 / 4) ** 0.25)
            Mc = S.Mc(np.array([d['rho0']]), np.array([d['sig'] ** 2]), Yd[:1], Yb[:1])[:, 0]
            d['Vc2_halo'] = c.G * Mc / r
        if name == 'NFW':
            d['rhos'], d['rs'] = float(np.exp(P[0, nU])), float(np.exp(P[0, nU + 1]))
        res[name] = d
    # profile likelihood in sigma for I2 (only fixed-Upsilon configs): chi2 min over rho0 per sigma
    if not ups_free:
        ls = np.log(np.logspace(np.log10(5), np.log10(500), 61))
        lr = np.log(np.logspace(2, 12, 81))
        mesh = np.stack(np.meshgrid(lr, ls, indexing='ij'), -1).reshape(-1, 2)
        v = obj('I2')(mesh).reshape(len(lr), len(ls))
        prof = v.min(axis=0)
        res['I2']['sig_profile'] = (np.exp(ls), prof)
    return res

def fit_galaxy(g):
    fn = OUT + g['name'] + '.pkl'
    if os.path.exists(fn):
        return g['name'], 'skip'
    t = time.time()
    S = c.IsoSolver(g, hmax=0.03)
    out = dict(gal={k: v for k, v in g.items()})
    for floor in (0.0, 0.05):
        out[(False, floor)] = fit_config(g, S, False, floor)
        out[(True, floor)] = fit_config(g, S, True, floor, fixed_res=out[(False, floor)])
    pickle.dump(out, open(fn, 'wb'))
    return g['name'], time.time() - t

if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    gal = c.load_sample()
    only = [a for a in sys.argv[2:]]
    if only: gal = [g for g in gal if g['name'] in only]
    npr = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    if npr > 1:
        from multiprocessing import Pool
        with Pool(npr) as p:
            for nm, tt in p.imap_unordered(fit_galaxy, gal):
                print(nm, tt, flush=True)
    else:
        for g in gal:
            print(*fit_galaxy(g), flush=True)
