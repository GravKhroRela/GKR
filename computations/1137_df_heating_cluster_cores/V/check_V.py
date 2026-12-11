"""Dossier 1137 (V, take-over): extra checks.
1) satellite law tables: q solves V'(q) = g_b; M_ch = r^2 q / G (no -M* term);
2) host particle masses by radius;
3) centring: shrinking-sphere centre of the charge at the final snapshot, and beta re-measured about it;
4) mass bookkeeping of satellites (entry truncation, stripped particles, bound remnant).
"""
import sys, os, json
import numpy as np
sys.path.insert(0, '.')
from setup import sat_tables, q_of_gb, Vp, RTAB, G, A0, re_shen
from analyse import read_snap, bound_charge_points, profile, fit_gnfw, fit_pl, fit_cnfw, EDGES, RC

# 1) law check
gb = np.logspace(-2, 3, 11) * A0
q = q_of_gb(gb)
print('max |Vp(q)/g_b - 1| =', np.max(np.abs(Vp(q) / gb - 1)))
for Ms in (5e10, 3e11):
    Mst, Mch = sat_tables(Ms, 'law')
    for r in (1, 5, 10, 20, 30):
        i = np.searchsorted(RTAB, r)
        print(f'law Ms={Ms:.1e} r={RTAB[i]:.1f} M*={Mst[i]:.3g} Mch={Mch[i]:.3g} ratio={Mch[i]/Mst[i]:.2f}')
    Mst, Mn = sat_tables(Ms, 'nfw')
    for r in (5, 20):
        i = np.searchsorted(RTAB, r)
        print(f'nfw Ms={Ms:.1e} r={RTAB[i]:.1f} Mch={Mn[i]:.3g}')


def shrink_centre(x, m, r0=100.0, rmin=3.0):
    c = np.zeros(3); r = r0
    while r > rmin:
        k = np.linalg.norm(x - c, axis=1) < r
        c = (x[k] * m[k, None]).sum(0) / m[k].sum()
        r *= 0.85
    return c


def remeasure(run, isnap=3):
    meta = json.load(open(os.path.join(run, 'meta.json')))
    S = read_snap(os.path.join(run, f'out_snap{isnap:02d}.bin'))
    ch = S['ty'] < 1.5
    host = S['ty'] < 0.5
    x, m = S['x'][ch], S['m'][ch]
    if meta['p']['kind'] != 'nosat' and len(S['sats']):
        b = bound_charge_points(meta, S['sats'])
        for p, w in b['ch']:
            x = np.vstack([x, p]); m = np.concatenate([m, w])
    c = shrink_centre(x, m)
    out = {}
    for lab, cc in (('origin', np.zeros(3)), ('shrink', c)):
        r = np.linalg.norm(x - cc, axis=1)
        rho, neff = profile(r, m)
        b, eb = fit_gnfw(rho, neff, meta['rs'])
        out[lab] = (b, fit_pl(rho, neff, 5, 20), fit_cnfw(rho, neff, meta['rs']))
    rh = np.linalg.norm(S['x'][host], axis=1); mh = S['m'][host]
    sel = [(rh < 10), (rh > 10) & (rh < 100), (rh > 100) & (rh < 1000), rh > 1000]
    mstat = [(np.median(mh[s]), mh[s].max(), s.sum()) for s in sel]
    return c, out, mstat, S


runs = sys.argv[1:] or ['nosat', 'ref_law', 'a_none', 'b_nfw', 'fex09_law', 'm04_law',
                        'ref_law_s11', 'a_none_s11', 'b_nfw_s11', 'nosat_ic2', 'ref_law_N1M']
for run in runs:
    c, out, mstat, S = remeasure(run)
    print(f"{run:12s} centre offset {np.linalg.norm(c):.2f} kpc  beta/loc/logrc origin "
          f"{out['origin'][0]:.3f}/{out['origin'][1]:.3f}/{out['origin'][2]:.2f}  shrink "
          f"{out['shrink'][0]:.3f}/{out['shrink'][1]:.3f}/{out['shrink'][2]:.2f}")
    if run in ('nosat', 'ref_law'):
        print('   host particle mass (median, max, n) r<10, 10-100, 100-1000, >1000:',
              [(f'{a:.2g}', f'{b:.2g}', n) for a, b, n in mstat])
    ty = S['ty']
    meta = json.load(open(os.path.join(run, 'meta.json')))
    if meta['sats']:
        st = S['m'][ty > 1.5].sum(); chs = S['m'][(ty > 0.5) & (ty < 1.5)].sum()
        bst = S['sats'][:, 5].sum(); bch = S['sats'][:, 6].sum()
        print(f"   stripped stars {st:.3g} charge {chs:.3g}; bound stars {bst:.3g} charge {bch:.3g}; "
              f"sum stars {st + bst:.3g} of {sum(s['M'] for s in meta['sats']):.3g} input")
