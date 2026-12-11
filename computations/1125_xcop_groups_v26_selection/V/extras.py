"""Sensitivity / diagnostic extras for the report."""
import os, sys, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import xcop, groups
from gkr_core import A0, FPG, SIG, PEN_NAISS, PEN_RET, U1

print("== X-COP diagnostics ==")
for beta in (0.0, 0.4):
    allp = [(r['name'], d) for r in xcop.rows for d in xcop.analyse(r, beta)]
    for lab, _ in xcop.RAD:
        P = [d for n, d in allp if d['rad'] == lab]
        print(f"beta={beta} {lab:8s}: P stable {sum(d['p_stable'] for d in P)}/12, Delta_d<0 {sum(d['dd']<0 for d in P)}/12, "
              f"Delta_phi<0 {sum(d['df']<0 for d in P)}/12, forced {sum(d['forced'] for d in P)}/12, "
              f"min E'(0)_d/(rho_d sig^2) {min((d['e0']/(d['rd']*SIG**2)) if not d['forced'] else np.inf for d in P):.1f}, "
              f"pen_naiss/max|E'(0)| {PEN_NAISS/min(abs(d['e0']) for d in P if not d['forced']):.1e}")
r2 = np.array([d['ratio'] for n, d in allp if d['rad'] == 'R200'])
for m in (1.1, 1.15, 1.2, 1.3):
    print(f"R200: above with margin {m}: {(r2 > m).sum()}/12")
print("\n== groups: NP-unstable points ==")
S = {r['name']: groups.setup(r) for r in groups.rows}
neg = 0
for r in groups.rows:
    s = S[r['name']]
    for k in groups.RADS:
        for v in groups.VARIANTS:
            p = groups.point(s, k * s['R500'], *v)
            neg += p['rd'] < 0
            if not p['nps']:
                print(f"{r['name']:8s} r={k} v={v}: ratio {p['ratio']:.2f} {p['obs']}, q_d/a0={p['qd']/A0:.3f}, rho_d={p['rd']:.3e}, "
                      f"(U1+q^2/2)/4piG={ (U1(np.array([p['qd']]))[0]+p['qd']**2/2)/FPG:.3e}, rho_d sig^2={p['rd']*SIG**2:.3e}, M*={p['Ms']:.2e}, Re={p['Re']:.1f}")
print("negative rho_d occurrences:", neg)
print("\n== groups: C4 with radii <= 0.5 R500 only ==")
order = sorted(groups.rows, key=lambda r: S[r['name']]['M500'])
for r in order:
    s = S[r['name']]
    n = sum(all(groups.point(s, k * s['R500'], *v)['obs'] == 'above' and groups.point(s, k * s['R500'], *v)['nps']
                for k in groups.RADS[:4]) for v in groups.VARIANTS)
    nnp = sum(all(groups.point(s, k * s['R500'], *v)['nps'] for k in groups.RADS) for v in groups.VARIANTS)
    nab = sum(all(groups.point(s, k * s['R500'], *v)['obs'] == 'above' for k in groups.RADS) for v in groups.VARIANTS)
    print(f"{r['name']:11s} M500={s['M500']/1e13:5.2f}: good(r<=0.5R500) {n}/8, NP stable all radii {nnp}/8, above all radii {nab}/8")
