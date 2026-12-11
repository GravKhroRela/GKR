"""C6 structural check: radius where the frozen NFW charge field equals a0; uniqueness of solutions."""
import sys, json
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, '.')
from model import NFW, FB, G, A0
out = []
for M in (0.4e15, 1e15, 2e15):
    h = NFW(M)
    q = lambda r: G * (1 - FB) * h.M(r) / r ** 2 / A0
    rr = np.logspace(-2, 3.5, 2000)
    out.append('M200=%.1e: q_NFWcharge/a0 at 1,10,50,100,200 kpc = %s ; min over r<200 = %.2f ; q=a0 at r = %.0f kpc' % (
        M, ', '.join('%.2f' % q(r) for r in (1, 10, 50, 100, 200)), q(rr[rr < 200]).min(), brentq(lambda r: q(r) - 1, 50, 5000)))
R = json.load(open('res_v1130.json'))
ns = {}
for r in R['A']:
    ns.setdefault(r['nsol'], []).append(r['sig'])
out.append('number of matched solutions per (point, sigma): ' + '; '.join('%d sol: %d cases (sig %d-%d)' % (k, len(v), min(v), max(v)) for k, v in sorted(ns.items())))
prot = [r for r in R['A'] if r['sig'] <= 500]
out.append('protocol range: nsol set = %s' % sorted(set(r['nsol'] for r in prot)))
# per-point verdict counts at sigma = 500
def v(val, o, t1, t2):
    d = abs(val - o); return 0 if d <= t1 else (1 if d <= t2 else 2)
for s in (450, 500, 600, 650):
    rs = [r for r in R['A'] if r['sig'] == s and r['ok']]
    w = [max(v(r['gamma'], 1.16, .09, .18), v(r['beta'], .5, .17, .34), v(r['logrc'], 1.14, .22, .44)) for r in rs]
    out.append('sigma=%d: per-point worst verdict counts OUI/PARTIEL/NON = %d/%d/%d ; points with r1<=200: %d' % (s, w.count(0), w.count(1), w.count(2), sum(r['r1'] <= 200 for r in rs)))
open('out_c6.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
