"""1249 / V - Q2 (continued): one step gain for all objects ; stability of the Milky Way solution.

1. Step g = Pi0 [0 -> g1] around q_c (d = 0.3 in ln q), k = 0.3, for q_c = 0.006 ... 0.0003 a0 : shooting for the MW and
   for the isolated objects of v1 ; R_h, r_c (edge of the charge with the gain) and lam(r_c) (law intact if >= 0.99 and r_c unchanged).
2. Stability of the MW solution (k = 0.3, g1 = 1.5, q_c = 0.006 a0): net inward pressure F_g(R) on the trial family
   (width fixed to the width of the shot solution) ; a stable equilibrium has dF_g/dR > 0 at the root.
Run: python3 -I -B v2b_objects.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1249/V')
from lib1249 import *

OUT = '/home/claude/gkr/dossier_1249/V/v2b_objects_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

k = 0.3; K = k * KU
OBJ = (('MW 6e10, 180', 6e10, 180.0, True), ('1e11, 254', 1e11, 254.0, False), ('3e10, 137', 3e10, 137.0, False),
       ('M33-like 8.6e9, 121', 8.6e9, 121.0, False), ('LMC-like 3.2e9, 107', 3.2e9, 107.0, False),
       ('dwarf 1e9, 80', 1e9, 80.0, False), ('dwarf 1e8, 40', 1e8, 40.0, False))
P('# 1249 V - Q2b ; k = %.1f, ell = %.0f kpc' % (k, ell_of_K(K)))
P('## 1. one step for all objects: R_h, r_c (v27 r_ex in brackets), lam(r_c)')
for qc in (0.006, 0.003, 0.0015, 0.0007, 0.0003):
    for g1 in (1.5, 3.0):
        gain = Gain('step', g0=0.0, g1=g1, qc=qc * A0, d=0.3)
        P('  q_c = %g a0, g1 = %g Pi0' % (qc, g1))
        for name, Mb, rex, mw in OBJ:
            bar, N = galaxy(Mb, rex, mw)
            prof = law_profile(N, bar, gain)
            s = shoot_g(gain, K, prof, nscan=36, nbis=55, max_step=1.4, rmax=12000.0)
            if s['ok']:
                st = domain_stats_g(s, K, prof, gain)
                ok = (st['lam_rc'] >= 0.99) and (prof['rc'] > 0.97 * rex)
                extra = ''
                if mw:
                    extra = ' lam(211, 262, 409) = %.3f %.3f %.3f' % tuple(float(st['lam_at'](d)) for d in (211.5, 262.0, 409.0))
                P('    %-22s r_c = %5.1f (%3.0f)  R_h = %6.0f  lam(r_c) = %.4f  law intact: %-5s%s'
                  % (name, prof['rc'], rex, st['Rh'], st['lam_rc'], ok, extra))
            else:
                P('    %-22s r_c = %5.1f (%3.0f)  no stationary domain' % (name, prof['rc'], rex))

P('\n## 2. stability of the MW domain, step g1 = 1.5 Pi0 at q_c = 0.006 a0, k = 0.3')
gain = Gain('step', g0=0.0, g1=1.5, qc=0.006 * A0, d=0.3)
w = 2 * (555 - 467)          # ~ width of the shot solution between lam = 0.95 and 0.1 (v2: R(0.95) 333, R(0.1) 555)
for w in (200.0, 300.0, 450.0):
    line = []
    for Rh in (300, 350, 400, 450, 500, 550, 600, 700):
        r0 = Rh - w / 2
        if r0 < 180: continue
        b = wall_balance_g(r0, w, N_MW, MW, gain, K=K)
        line.append('R_h=%d: %+.3f' % (Rh, b['F'] / PI0))
    P('  w = %.0f kpc : F_g(R) [Pi0] = ' % w + '  '.join(line))
P('  (F_g > 0: net pull inward ; F_g < 0: net push outward ; stable root where F_g goes from - to + with increasing R)')

open(OUT, 'w').write('\n'.join(out) + '\n')
