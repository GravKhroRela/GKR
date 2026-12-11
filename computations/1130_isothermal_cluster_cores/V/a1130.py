"""Tables and verdicts from res_v1130.json (dossier 1130, V)."""
import json
import numpy as np
from collections import defaultdict

R = json.load(open('res_v1130.json'))
OBS = dict(beta=(0.50, 0.17, 0.34), logrc=(1.14, 0.22, 0.44), gamma=(1.16, 0.09, 0.18))
out = []
P = out.append


def vd(key, val):
    o, t1, t2 = OBS[key]
    d = abs(val - o)
    return d, ('OUI' if d <= t1 else ('PARTIEL' if d <= t2 else 'NON'))


RANK = {'OUI': 0, 'PARTIEL': 1, 'NON': 2}
P('# sanity')
for l in R['sanity']:
    P('- ' + l)

A = R['A']
by_sig = defaultdict(list)
for r in A:
    by_sig[r['sig']].append(r)
P('\n# Rule (a): grid means vs sigma_c (18 points); C5 = r1<=200 kpc for all points')
P('| sigma_c | n ok | <r1> (min-max) kpc | <rho0> | <gamma> | C4 | <beta> | C2 | <log rc> | C3 | worst | C5 | max q/a0 (min-max over grid) | C6 |')
summ = {}
for s in sorted(by_sig):
    rs = [r for r in by_sig[s] if r['ok']]
    if not rs:
        P('| %d | 0 | no solution |' % s)
        continue
    g = np.mean([r['gamma'] for r in rs]); b = np.mean([r['beta'] for r in rs]); c = np.mean([r['logrc'] for r in rs])
    vg, vb, vc = vd('gamma', g), vd('beta', b), vd('logrc', c)
    worst = max((vg[1], vb[1], vc[1]), key=RANK.get)
    r1 = [r['r1'] for r in rs]
    q = [r['qmax'] for r in rs]
    c5 = all(x <= 200 for x in r1) and len(rs) == 18
    c6 = all(x < 1 for x in q)
    summ[s] = (worst, vg, vb, vc)
    P('| %d | %d | %.1f (%.1f-%.1f) | %.2e | %.3f | %s | %.3f | %s | %.2f | %s | %s | %s | %.2f (%.2f-%.2f) | %s |' % (
        s, len(rs), np.mean(r1), min(r1), max(r1), np.mean([r['rho0'] for r in rs]), g, vg[1], b, vb[1], c, vc[1], worst,
        'OUI' if c5 else 'NON', np.mean(q), min(q), max(q), 'OUI' if c6 else 'NON'))

prot = [s for s in summ if s <= 500]
best = min(prot, key=lambda s: (RANK[summ[s][0]], summ[s][2][0] / 0.17 + summ[s][3][0] / 0.22 + summ[s][1][0] / 0.09))
P('\nBest sigma_c in protocol range (200-500): %d km/s, worst criterion %s' % (best, summ[best][0]))
for lev in ('OUI', 'PARTIEL'):
    ok = [s for s in prot if RANK[summ[s][0]] <= RANK[lev]]
    P('sigma_c range (protocol) with all of C2-C4 >= %s: %s' % (lev, ok if ok else 'none'))
    oke = [s for s in summ if RANK[summ[s][0]] <= RANK[lev]]
    P('  incl. extended 550-1000 (diagnostic, outside protocol): %s' % (oke if oke else 'none'))
for key in ('beta', 'logrc', 'gamma'):
    for lev in ('OUI', 'PARTIEL'):
        ok = [s for s in summ if RANK[vd(key, np.mean([r[key] for r in by_sig[s] if r['ok']]))[1]] <= RANK[lev]]
        P('  %s >= %s at sigma_c: %s' % (key, lev, ok if ok else 'none'))

# per-point best sigma (protocol range)
P('\n# Rule (a) per grid point: best sigma_c in 200-500 (min of worst, then summed normalized deviation)')
P('| M200 | M* | Re | best sig | r1 | rho0 | gamma | beta | log rc | rms_c | q_max/a0 | sig range all>=PARTIEL | sig range beta>=PARTIEL |')
pts = defaultdict(list)
for r in A:
    pts[(r['M200'], r['Ms'], r['Re'])].append(r)
for k in sorted(pts):
    rs = [r for r in pts[k] if r['ok'] and r['sig'] <= 500]
    def score(r):
        v = [vd('gamma', r['gamma']), vd('beta', r['beta']), vd('logrc', r['logrc'])]
        return (max(RANK[x[1]] for x in v), v[0][0] / 0.09 + v[1][0] / 0.17 + v[2][0] / 0.22)
    bb = min(rs, key=score)
    part = [r['sig'] for r in pts[k] if r['ok'] and score(r)[0] <= 1]
    pb = [r['sig'] for r in pts[k] if r['ok'] and RANK[vd('beta', r['beta'])[1]] <= 1]
    P('| %.1e | %.1e | %g | %d | %.1f | %.2e | %.3f | %.3f | %.2f | %.2f | %.2f | %s | %s |' % (
        k[0], k[1], k[2], bb['sig'], bb['r1'], bb['rho0'], bb['gamma'], bb['beta'], bb['logrc'], bb['rms_c'], bb['qmax'],
        ('%d-%d' % (min(part), max(part))) if part else 'none', ('%d-%d' % (min(pb), max(pb))) if pb else 'none'))

# full table at a few sigma
for s in (300, 400, 500, 700):
    P('\n# Full grid at sigma_c = %d' % s)
    P('| M200 | M* | Re | r1 | rho0 | gamma | beta (rms) | beta_loc 5-20 | log rc (rms) | q_max/a0 | q(r1)/a0 | M_c(<10)/M_NFW,c(<10) |')
    for r in sorted(by_sig[s], key=lambda r: (r['M200'], r['Ms'], r['Re'])):
        if not r['ok']:
            P('| %.1e | %.1e | %g | no solution |' % (r['M200'], r['Ms'], r['Re'])); continue
        P('| %.1e | %.1e | %g | %.1f | %.2e | %.3f | %.3f (%.2f) | %.3f | %.2f (%.2f) | %.2f | %.2f | %.2f |' % (
            r['M200'], r['Ms'], r['Re'], r['r1'], r['rho0'], r['gamma'], r['beta'], r['rms_b'], r['beta_loc'],
            r['logrc'], r['rms_c'], r['qmax'], r['q_r1'], r['Mc10'] / r['Mn10']))

# rule (b)
P('\n# Rule (b): sigma_c = BCG luminosity-weighted sigma_los in aperture R_e')
P('| M200 | M* | Re | sig ap (BCG+NFW) | sig 3D<Re | sig ap (BCG+(1-fb)NFW) | sig ap BCG only | sig self-consistent | r1 | rho0 | gamma | beta | log rc | q_max/a0 | C5 | C6 |')
B, Bm = R['B'], R['Bm']
for b, r in zip(B, Bm):
    P('| %.1e | %.1e | %g | %.0f | %.0f | %.0f | %.0f | %.0f | %.1f | %.2e | %.3f | %.3f | %.2f | %.2f | %s | %s |' % (
        b['M200'], b['Ms'], b['Re'], b['ap_full'], b['s3_full'], b['ap_charge'], b['ap_bcgonly'], b['ap_selfcons'],
        r['r1'], r['rho0'], r['gamma'], r['beta'], r['logrc'], r['qmax'], 'OUI' if r['r1'] <= 200 else 'NON',
        'OUI' if r['qmax'] < 1 else 'NON'))
for lab, key in (('baseline (BCG + full NFW)', 'Bm'), ('BCG + (1-fb) NFW', 'Bc'), ('self-consistent (BCG + final charge)', 'Bs')):
    rs = [r for r in R[key] if r['ok']]
    g = np.mean([r['gamma'] for r in rs]); b = np.mean([r['beta'] for r in rs]); c = np.mean([r['logrc'] for r in rs])
    vg, vb, vc = vd('gamma', g), vd('beta', b), vd('logrc', c)
    worst = max((vg[1], vb[1], vc[1]), key=RANK.get)
    P('Rule (b) %s: n=%d <sig>=%.0f <gamma>=%.3f (%s, dev %.2f) <beta>=%.3f (%s, dev %.2f) <log rc>=%.2f (%s, dev %.2f) -> %s ; r1 %.1f-%.1f ; q_max/a0 %.2f-%.2f' % (
        lab, len(rs), np.mean([r['sig'] for r in rs]), g, vg[1], vg[0], b, vb[1], vb[0], c, vc[1], vc[0], worst,
        min(r['r1'] for r in rs), max(r['r1'] for r in rs), min(r['qmax'] for r in rs), max(r['qmax'] for r in rs)))
    for M in (0.4e15, 1e15, 2e15):
        sub = [r for r in rs if r['M200'] == M]
        P('   M200=%.1e: <gamma>=%.3f <beta>=%.3f <log rc>=%.2f' % (M, np.mean([r['gamma'] for r in sub]),
          np.mean([r['beta'] for r in sub]), np.mean([r['logrc'] for r in sub])))

# C6 reference: uniform core
G = 4.30091e-6
A0 = 1.132e-10 * 3.0857e19 / 1e6
P('\n# C6 reference: uniform core of radius R, q(R) = (4pi/3) G rho R <= a0  ->  rho_max = 3 a0/(4 pi G R)')
for Rr in (10, 15, 20):
    P('R = %d kpc: rho_max = %.3e Msun/kpc^3 ; M(<R) max = %.3e Msun' % (Rr, 3 * A0 / (4 * np.pi * G * Rr), A0 * Rr ** 2 / G))
open('out_v1130.txt', 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
