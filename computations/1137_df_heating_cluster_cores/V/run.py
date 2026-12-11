"""Dossier 1137 (V): build a model, run the C code, store outputs.
usage: python3 -I run.py NAME [key=value ...]
keys: M200 (1e15), Ms (1.5e12), Re (30), fex (0.7), kind (law|nfw|none|nosat), N (500000),
      T (6 Gyr), tin (3 Gyr: entry window), seed (orbit seed, 7), dt (0.001), ic (IC seed, 1)
"""
import sys
import os
import json
import time
import subprocess
import numpy as np
sys.path.insert(0, '.')
from setup import (host_profiles, eddington, sample_host, sat_tables, re_shen, RTAB, NR, TU, G)

P0 = dict(M200=1e15, Ms=1.5e12, Re=30.0, fex=0.7, kind='law', N=500000, T=6.0, tin=3.0,
          seed=7, dt=0.001, ic=1, alpha=1.5, rlo=3.0)


def sat_masses(fex, Ms):
    if abs(fex - 0.7) < 1e-6 and abs(Ms - 1.5e12) < 1:
        return [3e11, 2.5e11, 2e11, 1.5e11, 1e11, 0.5e11]
    if abs(fex - 0.9) < 1e-6 and abs(Ms - 1.5e12) < 1:
        return [3e11, 3e11, 2.5e11, 2e11, 1.5e11, 1e11, 0.5e11]
    raise ValueError('satellite list undefined')


def main():
    name = sys.argv[1]
    p = dict(P0)
    for a in sys.argv[2:]:
        k, v = a.split('=')
        p[k] = type(P0[k])(v) if not isinstance(P0[k], float) else float(v)
    os.makedirs(name, exist_ok=True)
    Mseed = (1 - p['fex']) * p['Ms']
    Pf = host_profiles(p['M200'], Mseed, re_shen(Mseed))
    E, f = eddington(Pf)
    rng = np.random.default_rng(p['ic'])
    x, v, m, _ = sample_host(Pf, E, f, p['N'], p['alpha'], p['rlo'], 1.0, rng)
    N = len(m)
    sats = []
    if p['kind'] != 'nosat':
        masses = sat_masses(p['fex'], p['Ms'])
        ro = np.random.default_rng(p['seed'])
        for Msat in masses:
            R0 = ro.uniform(60, 200)
            vf = ro.uniform(0.3, 0.6)
            ts = ro.uniform(0, p['tin']) / TU
            u = ro.normal(size=3); u /= np.linalg.norm(u)
            w = ro.normal(size=3); w -= w.dot(u) * u; w /= np.linalg.norm(w)
            Mst, Mch = sat_tables(Msat, p['kind'])
            sats.append(dict(M=Msat, R0=R0, vf=vf, ts=ts, u=u, w=w, Mst=Mst, Mch=Mch))
    dt = p['dt']
    nsteps = int(round(p['T'] / TU / dt))
    snaps = [0, nsteps // 3, 2 * nsteps // 3, nsteps]
    Ncap = N + 800000
    hd = np.zeros(16)
    hd[:14] = [N, len(sats), NR, Ncap, dt, nsteps, 20, G, Mseed, Pf['seed'].a, 1e7, 4e7, p['ic'] + 13, len(snaps)]
    fn = os.path.join(name, 'input.bin')
    with open(fn, 'wb') as fo:
        hd.tofile(fo)
        np.array(snaps, float).tofile(fo)
        x.tofile(fo); v.tofile(fo); m.tofile(fo); np.zeros(N).tofile(fo)
        RTAB.tofile(fo)
        for s in sats:
            np.array([s['ts'], s['R0'], s['vf'], *s['u'], *s['w']]).tofile(fo)
            s['Mst'].tofile(fo); s['Mch'].tofile(fo)
    meta = dict(p=p, Mseed=Mseed, aseed=Pf['seed'].a, nsteps=nsteps, snaps=snaps, N=N,
                r200=Pf['halo'].r200, rs=Pf['halo'].rs,
                sats=[dict(M=s['M'], R0=s['R0'], vf=s['vf'], ts_Gyr=s['ts'] * TU) for s in sats])
    json.dump(meta, open(os.path.join(name, 'meta.json'), 'w'), indent=1)
    t0 = time.time()
    env = dict(os.environ, OMP_NUM_THREADS=os.environ.get('OMP_NUM_THREADS', '2'))
    subprocess.run(['./nbody', fn, os.path.join(name, 'out')], check=True, env=env)
    os.remove(fn)
    print(name, 'done', time.time() - t0, 's')


if __name__ == '__main__':
    main()
