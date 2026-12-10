"""Dossier 1118 (V), A1: treatment of the critical central density rho0_c (runaway of g_c onto a0).
For each galaxy/config of fitsP: (1) solver grid extended to R_EXT = 10 r_last (Keplerian baryons beyond the
last point) so that a runaway outside the data also counts as inadmissible; (2) the stored grid optimum is
re-checked on this extended grid; (3) for each sigma, rho0_c is located by bisection in ln rho0 (admissible
below, runaway above), and chi2 is evaluated at rho0 = rho0_c exp(-t), t from 1e-9 to 20, approaching rho0_c
from below; (4) the best admissible point (interior grid optimum or near-edge) is kept, sigma refined locally.
Upsilon kept at the stored best values in V2 (prior term added). -> fitsP/<galaxy>.pkl gets key ('edge', cfg)."""
import sys, os, pickle, glob, time
sys.path.insert(0, '/home/claude/gkr/dossier_1118/V')
import numpy as np
import v1118_core as c
D = '/home/claude/gkr/dossier_1118/V/'
CFGS = [(False, 0.0, 0.0), (False, 0.05, 0.0), (False, 0.0, 0.5), (False, 0.05, 0.5), (True, 0.0, 0.0)]
TS = np.concatenate([[0.0], np.logspace(-9, np.log10(20), 26)])

class PSolverExt(c.PSolver):
    def __init__(self, g, hmax=0.03, fext=10.0):
        super().__init__(g, hmax=hmax)
        xe = np.linspace(self.x[-1], np.log(fext * g['r'][-1]), int(np.ceil(np.log(fext) / 0.05)) + 1)[1:]
        self.x = np.concatenate([self.x, xe])
        xm = 0.5 * (self.x[1:] + self.x[:-1])
        self.rn = np.exp(self.x); self.rm = np.exp(xm)
        s = lambda V: V * np.abs(V)
        for key, V in (('g', g['Vg']), ('d', g['Vd']), ('b', g['Vb'])):
            V2 = s(V)
            self.P[key] = (c.phi_component(g['r'], V2, self.rn), c.phi_component(g['r'], V2, self.rm))

def run_cfg(g, S, cfg, st):
    ups_free, floor, eta = cfg
    r, V = g['r'], g['V']
    err = np.sqrt(g['e'] ** 2 + (floor * V) ** 2)
    s = lambda x: x * np.abs(x)
    out = {}
    for name in ('P1', 'P2'):
        f0 = st[name]
        # Upsilon of the stored optimum (fixed here)
        Mb = f0['Mb']
        Yd, Yb, pr = 0.5, 0.7, 0.0
        if ups_free:   # recover (Yd, Yb) of the stored V2 optimum from Mb and the stored model curve
            if g['hasbul'] and g['Lbul'] > 0:
                Ybs = 0.7 * 10 ** np.linspace(-0.4, 0.4, 161)
            else:
                Ybs = np.array([0.7])
            Yds = (Mb - g['Mgas'] - Ybs * g['Lbul']) / g['Ldisk']
            okY = Yds > 0; Ybs, Yds = Ybs[okY], Yds[okY]
            Mc, _ = S.Mc(np.full(len(Ybs), f0['rho0']), np.full(len(Ybs), f0['sig'] ** 2), Yds, Ybs, eta=eta)
            Vm = np.sqrt(np.clip(s(g['Vg'])[:, None] + Yds * s(g['Vd'])[:, None] + Ybs * s(g['Vb'])[:, None] + c.G * Mc / r[:, None], 0, None))
            j = np.argmin(np.sum((Vm - f0['Vmod'][:, None]) ** 2, axis=0))
            Yd, Yb = Yds[j], Ybs[j]
            pr = (np.log10(Yd / 0.5) / 0.1) ** 2 + ((np.log10(Yb / 0.7) / 0.1) ** 2 if (g['hasbul'] and g['Lbul'] > 0) else 0.0)
        Vb2 = s(g['Vg']) + Yd * s(g['Vd']) + Yb * s(g['Vb'])
        def chi(rho0, sig):
            Mc, ok = S.Mc(rho0, sig ** 2, Yd, Yb, eta=eta)
            Vm = np.sqrt(np.clip(Vb2[:, None] + c.G * Mc / r[:, None], 0, None))
            ch = np.sum(((Vm - V[:, None]) / err[:, None]) ** 2, axis=0) + pr
            return np.where(ok, ch, np.inf), ok
        def rho_c(sig):
            lo = np.full(sig.shape, np.log(1e1)); hi = np.full(sig.shape, np.log(1e14))
            _, okhi = chi(np.exp(hi), sig)
            for _ in range(32):
                mid = 0.5 * (lo + hi)
                _, ok = chi(np.exp(mid), sig)
                lo = np.where(ok, mid, lo); hi = np.where(ok, hi, mid)
            return lo, ~okhi     # ln rho0_c (admissible side), whether a runaway exists below 1e14
        def edge_scan(sig):
            lrc, has = rho_c(sig)
            S2 = np.repeat(sig, len(TS)); LR = (lrc[:, None] - TS[None, :]).ravel()
            ch, _ = chi(np.exp(LR), S2)
            j = np.argmin(ch)
            return ch[j], S2[j], LR[j], lrc[j // len(TS)], TS[j % len(TS)], has[j // len(TS)]
        # stored optimum checked on the extended grid
        chs, oks = chi(np.array([f0['rho0']]), np.array([f0['sig']]))
        best = dict(chi2=chs[0], sig=f0['sig'], rho0=f0['rho0'], t=np.nan, src='grid', stored_ok_ext=bool(oks[0]))
        if name == 'P1':
            sg = np.array([f0['sig']])
        else:
            sg = np.unique(np.concatenate([np.logspace(np.log10(5), np.log10(500), 31), [f0['sig']]]))
        ch, sb, lr, lrc, tb, has = edge_scan(sg)
        if name == 'P2':   # local refinement in sigma around the best edge point
            k = np.searchsorted(sg, sb)
            lo_, hi_ = sg[max(k - 1, 0)], sg[min(k + 1, len(sg) - 1)]
            ch2, sb2, lr2, lrc2, tb2, has2 = edge_scan(np.geomspace(lo_, hi_, 13))
            if ch2 < ch: ch, sb, lr, lrc, tb, has = ch2, sb2, lr2, lrc2, tb2, has2
        if ch < best['chi2']:
            best = dict(chi2=ch, sig=sb, rho0=np.exp(lr), t=tb, src='edge', stored_ok_ext=bool(oks[0]))
        best['rho0c_at_best_sig'] = float(np.exp(lrc)); best['runaway_exists'] = bool(has)
        best['Yd'], best['Yb'] = Yd, Yb
        best['dchi2_vs_grid'] = float(best['chi2'] - f0['chi2'])
        N = len(r); kk = 1 if name == 'P1' else 2; nU = (1 + int(g['hasbul'])) if ups_free else 0
        best.update(N=N, k=kk, chi2nu=best['chi2'] / (N - kk) if N > kk else np.nan,
                    BIC=best['chi2'] + (kk + nU) * np.log(N), Mb=Mb, sigBTF=f0['sigBTF'])
        Mc, ok = S.Mc(np.array([best['rho0']]), np.array([best['sig'] ** 2]), Yd, Yb, eta=eta)
        best['Vmod'] = np.sqrt(np.clip(Vb2 + c.G * Mc[:, 0] / r, 0, None)) if np.isfinite(best['chi2']) else np.full(N, np.nan)
        out[name] = best
    return out

def do(fn):
    d = pickle.load(open(fn, 'rb'))
    if ('edge', CFGS[0]) in d: return os.path.basename(fn), 'skip'
    t = time.time(); g = d['gal']
    S = PSolverExt(g)
    for cfg in CFGS:
        if cfg in d:
            d[('edge', cfg)] = run_cfg(g, S, cfg, d[cfg])
    pickle.dump(d, open(fn, 'wb'))
    return os.path.basename(fn), time.time() - t

if __name__ == '__main__':
    while not os.path.exists(D + 'fitsP/DONE'):   # wait for the light runner (see v1118_fitP_light.py)
        time.sleep(30)
    files = sorted(glob.glob(D + 'fitsP/*.pkl'))
    only = sys.argv[2:]
    if only: files = [f for f in files if os.path.basename(f)[:-4] in only]
    npr = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    if npr > 1:
        from multiprocessing import Pool
        with Pool(npr) as p:
            for a in p.imap_unordered(do, files): print(*a, flush=True)
    else:
        for f in files: print(*do(f), flush=True)
