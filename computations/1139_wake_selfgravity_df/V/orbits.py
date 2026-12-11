"""Dossier 1139 (verifier V): semi-analytic sinking of 13 GKR satellites in a static cluster host.

Chandrasekhar friction x F (local isotropic Jeans dispersion, charge + seed), monotonic Jacobi
truncation, satellite = Hernquist stars + law charge. Vectorised over realisations and F values.

Deposition measures (stellar mass, normalised by f_ex M* = 1.05e12):
  A  : stripped while the satellite is at R < 20 kpc, plus stars still bound at the end if R < 20
  B  : every stripped parcel weighted by the fraction of radial period its (E, L) orbit spends at r < 20
       (debris follows the satellite orbit at stripping time); remnant likewise at the end
  C  : bound stellar mass at the first crossing of R = 20 kpc (arrival only)
"""
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from model import Host, Sat, chandra_acc, G, TU, MSTAR, FEX

RDEP = 20.0
MASSES = [2e11] * 3 + [7.5e10] * 4 + [2.5e10] * 6


def frac_table(host, nrc=160, neta=41, nth=400):
    """Fraction of radial period spent at r < RDEP for orbits labelled by (ln r_c(E), eta = L/L_c)."""
    lrc = np.linspace(np.log(0.05), np.log(3000.0), nrc)
    eta = np.linspace(0.0, 1.0, neta)
    rc = np.exp(lrc)
    Ec = host.phi(rc) + 0.5 * host.vc(rc) ** 2
    RC, ETA = np.meshgrid(rc, eta, indexing='ij')
    E = (host.phi(RC) + 0.5 * host.vc(RC) ** 2)
    L = ETA * RC * host.vc(RC)
    L = np.maximum(L, 1e-8)

    def f(r):
        return host.phi(r) + 0.5 * L ** 2 / r ** 2 - E

    # pericentre in [1e-6, rc], apocentre in [rc, 1e5]
    def bis(lo, hi, sign):
        lo, hi = np.log(lo), np.log(hi)
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            fm = f(np.exp(mid))
            # inside allowed region f<0
            if sign < 0:   # pericentre: f>0 at lo, f<0 at hi
                hi, lo = np.where(fm < 0, mid, hi), np.where(fm < 0, lo, mid)
            else:          # apocentre: f<0 at lo, f>0 at hi
                lo, hi = np.where(fm < 0, mid, lo), np.where(fm < 0, hi, mid)
        return np.exp(0.5 * (lo + hi))
    rp = bis(np.full_like(RC, 1e-7), RC, -1)
    ra = bis(RC, np.full_like(RC, 1e6), +1)
    rp = np.minimum(rp, RC); ra = np.maximum(ra, RC)
    th = (np.arange(nth) + 0.5) / nth * np.pi
    frac = np.zeros_like(RC)
    for i in range(nrc):
        r = rp[i][:, None] + (ra[i] - rp[i])[:, None] * 0.5 * (1 - np.cos(th))[None, :]
        drdth = (ra[i] - rp[i])[:, None] * 0.5 * np.sin(th)[None, :]
        vr2 = 2 * (E[i][:, None] - host.phi(r)) - L[i][:, None] ** 2 / r ** 2
        vr = np.sqrt(np.maximum(vr2, 1e-12))
        w = drdth / vr
        # near-circular: w ill-defined, fall back to r_c
        tot = w.sum(1)
        inn = (w * (r < RDEP)).sum(1)
        fr = np.where(ra[i] - rp[i] > 1e-6 * rc[i], inn / np.maximum(tot, 1e-300), (rc[i] < RDEP) * 1.0)
        frac[i] = fr
    itp = RegularGridInterpolator((lrc, eta), frac, bounds_error=False, fill_value=None)
    lEc = Ec

    def lookup(Eo, Lo):
        lr = np.interp(Eo, lEc, lrc)                 # E_c increasing with r_c
        r_c = np.exp(lr)
        et = np.clip(Lo / (r_c * host.vc(r_c)), 0, 1)
        return np.clip(itp(np.stack([np.clip(lr, lrc[0], lrc[-1]), et], -1)), 0, 1)
    return lookup


def run(Fs=(1.0, 1.5, 2.0, 3.0), nreal=24, seed=1, dt=1e-4, T=6.0, R0=(80., 200.), vt=0.5,
        lnL_mode='var', lnL_const=3.0, charge=True, M200=1e15, tin=0.0, verbose=True):
    rng = np.random.default_rng(seed)
    host = Host(M200=M200)
    sats = {M: Sat(M, charge=charge) for M in sorted(set(MASSES))}
    scale = FEX * MSTAR / sum(MASSES)
    nsat = len(MASSES)
    # realisations: same initial conditions for every F
    R0s = rng.uniform(R0[0], R0[1], (nreal, nsat))
    nvec = rng.normal(size=(nreal, nsat, 3)); nvec /= np.linalg.norm(nvec, axis=-1, keepdims=True)
    tvec = rng.normal(size=(nreal, nsat, 3))
    tvec -= (tvec * nvec).sum(-1, keepdims=True) * nvec
    tvec /= np.linalg.norm(tvec, axis=-1, keepdims=True)
    tstart = rng.uniform(0, tin, (nreal, nsat)) / TU if tin > 0 else np.zeros((nreal, nsat))
    nF = len(Fs)
    shp = (nF, nreal, nsat)
    Fa = np.broadcast_to(np.array(Fs)[:, None, None], shp).ravel()
    Ms = np.broadcast_to(np.array(MASSES)[None, None, :] * scale, shp).ravel()
    typ = np.broadcast_to(np.array(MASSES)[None, None, :], shp).ravel()
    R0f = np.broadcast_to(R0s[None], shp).ravel()
    x = (np.broadcast_to(nvec[None], shp + (3,)).reshape(-1, 3) * R0f[:, None]).copy()
    v = (np.broadcast_to(tvec[None], shp + (3,)).reshape(-1, 3) * (vt * host.vc(R0f))[:, None]).copy()
    ts = np.broadcast_to(tstart[None], shp).ravel()
    N = x.shape[0]
    groups = {M: np.where(typ == M)[0] for M in sats}

    def tabs(rt):
        Mst, m = np.empty(N), np.empty(N)
        for M, idx in groups.items():
            s = sats[M]
            lr = np.log(rt[idx])
            Mst[idx] = np.interp(lr, s.lRT, s.Mst) * scale
            m[idx] = np.interp(lr, s.lRT, s.m) * scale
        return Mst, m

    def rjac(R):
        lk = (np.log(np.exp(host.interp(host.lMtot, R)) * np.maximum(3 - host.interp(host.slope, R), 0.05))
              - 3 * np.log(R) - np.log(scale))
        out = np.empty(N)
        for M, idx in groups.items():
            out[idx] = sats[M].rJ(lk[idx])
        return out

    lookup = frac_table(host)
    R = np.linalg.norm(x, axis=1)
    rt = rjac(R)
    Mst, m = tabs(rt)
    Mst0 = Mst.copy()
    lost_entry = Ms - Mst
    depA = np.zeros(N); depB = np.zeros(N); depC = np.zeros(N)
    arrived = np.zeros(N, bool)
    dead = m < 1e-4 * Ms

    def acc(x, v, R, m, active):
        Mt = np.exp(host.interp(host.lMtot, R))
        a = -G * Mt[:, None] / R[:, None] ** 3 * x
        vv = np.linalg.norm(v, axis=1)
        if lnL_mode == 'var':
            bmin = np.empty(N)
            for M, idx in groups.items():
                bmin[idx] = sats[M].r_half_bound(rt[idx])
            bmin = np.maximum(bmin, G * m / vv ** 2)
            lnL = 0.5 * np.log1p((R / bmin) ** 2)
        else:
            lnL = np.full(N, lnL_const) * (R > 0.1)
        adf = chandra_acc(host, R, vv, m, lnL, Fa)
        adf = np.where(active & ~dead, adf, 0.0)
        return a - (adf / vv)[:, None] * v

    nstep = int(round(T / TU / dt))
    t = 0.0
    active = ts <= t
    a = acc(x, v, R, m, active)
    t0 = time.time()
    for it in range(nstep):
        v += 0.5 * dt * a * active[:, None]
        x += dt * v * active[:, None]
        t += dt
        active = ts <= t
        R = np.linalg.norm(x, axis=1)
        # tides (monotonic)
        rtn = np.minimum(rt, rjac(R))
        rtn = np.where(active, rtn, rt)
        Mstn, mn = tabs(rtn)
        dM = Mst - Mstn
        if np.any(dM > 0):
            inside = R < RDEP
            depA += dM * inside
            E = host.phi(R) + 0.5 * (v * v).sum(1)
            L = np.linalg.norm(np.cross(x, v), axis=1)
            sel = dM > 0
            fr = np.zeros(N); fr[sel] = lookup(E[sel], L[sel])
            depB += dM * fr
        newarr = (~arrived) & (R < RDEP) & active
        depC[newarr] = Mstn[newarr]
        arrived |= newarr
        rt, Mst, m = rtn, Mstn, mn
        dead = m < 1e-4 * Ms
        a = acc(x, v, R, m, active)
        v += 0.5 * dt * a * active[:, None]
        if verbose and it % 10000 == 0:
            print(f'  step {it}/{nstep}  {time.time() - t0:.0f}s', flush=True)
    # remnants
    R = np.linalg.norm(x, axis=1)
    depA += Mst * (R < RDEP)
    E = host.phi(R) + 0.5 * (v * v).sum(1); L = np.linalg.norm(np.cross(x, v), axis=1)
    depB += Mst * lookup(E, L)
    norm = FEX * MSTAR
    rs = lambda q: q.reshape(shp)
    res = dict(Fs=list(Fs), fA=rs(depA).sum(-1) / norm, fB=rs(depB).sum(-1) / norm,
               fC=rs(depC).sum(-1) / norm, entered=rs(Mst0).sum(-1) / norm,
               lost_entry=rs(lost_entry).sum(-1) / norm,
               Rend=rs(R), Mbend=rs(Mst) / rs(Ms), arrived=rs(arrived))
    return res, host


def summarize(res, label):
    lines = [f'== {label}']
    for i, F in enumerate(res['Fs']):
        fA, fB, fC = res['fA'][i], res['fB'][i], res['fC'][i]
        lines.append(f'F={F:4.1f}  fA={fA.mean():.3f}+-{fA.std():.3f} [{np.percentile(fA,16):.3f},{np.percentile(fA,84):.3f}]'
                     f'  fB={fB.mean():.3f}+-{fB.std():.3f}  fC={fC.mean():.3f}+-{fC.std():.3f}'
                     f'  entered={res["entered"][i].mean():.3f}  arrived/13={res["arrived"][i].sum(-1).mean():.1f}'
                     f'  bound_end={res["Mbend"][i].mean():.3f}')
    return '\n'.join(lines)


if __name__ == '__main__':
    cfg = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    label = cfg.pop('label', 'ref')
    res, host = run(**cfg)
    s = summarize(res, label + ' ' + json.dumps(cfg))
    print(s)
    with open('runs_out.txt', 'a') as fh:
        fh.write(s + '\n')
    np.savez(f'res_{label}.npz', **{k: np.asarray(v) for k, v in res.items()})
