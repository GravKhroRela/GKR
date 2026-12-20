"""1248 / V - Q1: does the v27 stationary-sphere balance admit a solution for k = K_u/K_u,v27 in [0.125, 0.42] ?

Balance (v27, 'Bilan complet'; 1216/1230/1237):   F(k) = Pi(lam_c) + k B1 + C - J_c = 0   for a stationary sphere,
  Pi(lam_c) = Pi0 lam_c/(1+lam_c) = Pi0/2 (lam_c = 1, law inside),  B1 = 2 K_u,v27 int u'^2/r dr >= 0,
  C >= 0 (uncompensated own-field stress), J_c = int rho (V'(q) - g_b) dr (over-supported charge).
F is affine in k with slope B1 >= 0, so F(k) >= F(0) = Pi0/2 + C - J_c =: G0. If G0 > 0 on every profile, no k works.
Parts:
  A. reproduction of 1237 (k = 1 and 0.2) and F at k = 0.125, 0.3, 0.42 on the 1216/1230 trial family;
  B. dense scan of walls (centre r0 = 20-800 kpc, width w = 2-1200 kpc, including walls inside r_ex): min of G0 and
     of F(k) ; widths tied to ell(k) as well ;
  C. self-consistent check: shooting a stationary MW domain with NO conserved activity (mu = 0, i.e. the v27 action)
     at k = 0.125, 0.3, 0.42 (fixed law charge) -> must find nothing ;
  D. independent check of the identity at k = 1: F vs int(-lam') J dr (local gain J that would make lam stationary).
Run: python3 -I -B v1_wall.py   (writes v1_wall_out.txt here only)
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1237/V')
from lib1237 import *          # constants, shoot_K, wall_balance (lib1230), mw_law_profile (lib1234)

OUT = '/home/claude/gkr/dossier_1248/V/v1_wall_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

KS = (0.125, 0.3, 0.42)
P('# Q1 - v27 wall balance with k = K_u/K_u,v27 ; Pi0 = %.4e Msun(km/s)^2/kpc^3 ; ell(k=1) = %.1f kpc' % (PI0, ELL0))
for k in (1.0,) + KS:
    P('  k = %.3f : V_inf = %.2f km/s, ell = %.1f kpc' % (k, vinf_of_K(k * KU), ell_of_K(k * KU)))

# ---------------- A. reproduction + window ----------------
P('\n## A. 1216/1230 trial family (lam = 1 to r0, C^2 step of width w), MW law charge, r_ex = 180 kpc  [units Pi0]')
P('  r0    w   R_h  |   B1      C      J_c  |  G0=F(0)  F(0.125)  F(0.2)  F(0.3)  F(0.42)  F(1)')
for r0, w in ((180, 25), (180, 100), (250, 100), (180, 300), (250, 300), (180, 600), (250, 600), (180, 780)):
    b = wall_balance(r0, w, lambda r: 0.0 * r)
    B1, C, J = b['B'] / PI0, b['C'] / PI0, b['Jc'] / PI0
    G0 = 0.5 + C - J
    P('  %4d %4d %5.0f | %7.3f  %6.3f  %6.3f |  %6.3f   %6.3f   %6.3f  %6.3f  %6.3f  %6.2f'
      % (r0, w, b['Rh'], B1, C, J, G0, G0 + 0.125 * B1, G0 + 0.2 * B1, G0 + 0.3 * B1, G0 + 0.42 * B1, G0 + B1))
P('  (1237 reference, k = 1: 76.37 / 17.31 / 12.7 / - / 3.6 / 1.83 / 1.63 / 1.36 ; k = 0.2: 18.5 / 5.2 / 3.4 / - / 1.25 / 0.83 / 0.76 / 0.70)')

# ---------------- B. dense scan ----------------
P('\n## B. dense scan: r0 = 20-800 kpc, w = 2-1200 kpc (walls inside and outside r_ex)')
r0s = [20, 40, 60, 90, 120, 150, 170, 180, 200, 250, 300, 400, 500, 650, 800]
ws = [2, 5, 10, 25, 50, 100, 200, 300, 450, 600, 800, 1000, 1200]
rows = []
for r0 in r0s:
    for w in ws:
        b = wall_balance(r0, w, lambda r: 0.0 * r)
        rows.append((r0, w, b['B'] / PI0, b['C'] / PI0, b['Jc'] / PI0))
rows = np.array(rows)
G0 = 0.5 + rows[:, 3] - rows[:, 4]
j = np.argmin(G0)
P('  %d profiles ; min G0 = F(k->0) = %.4f Pi0 at r0 = %d, w = %d (C = %.4f, J_c = %.4f)'
  % (len(rows), G0[j], rows[j, 0], rows[j, 1], rows[j, 3], rows[j, 4]))
P('  max J_c over the scan = %.3f Pi0 ; min (C - J_c) = %.4f Pi0 ; profiles with J_c > 0.01 Pi0: %d (all with C - J_c >= %.3f)'
  % (rows[:, 4].max(), (rows[:, 3] - rows[:, 4]).min(), (rows[:, 4] > 0.01).sum(),
     (rows[rows[:, 4] > 0.01, 3] - rows[rows[:, 4] > 0.01, 4]).min() if (rows[:, 4] > 0.01).any() else np.nan))
for k in KS:
    F = G0 + k * rows[:, 2]
    i = np.argmin(F)
    P('  k = %.3f : min F = %.3f Pi0 at r0 = %d, w = %d (B = k B1 = %.3f, C - J_c = %.3f) ; F > 0 on all %d profiles: %s'
      % (k, F[i], rows[i, 0], rows[i, 1], k * rows[i, 2], rows[i, 3] - rows[i, 4], len(F), bool((F > 0).all())))
P('  walls with r0 < r_ex (overlapping the charge): min G0 = %.3f Pi0 (J_c grows, but C grows faster)'
  % G0[rows[:, 0] < 180].min())
P('  table of G0 (k-independent part) [Pi0]:  rows r0, columns w = ' + ' '.join('%d' % x for x in ws))
for r0 in r0s:
    sel = rows[:, 0] == r0
    P('   %4d : ' % r0 + ' '.join('%7.3f' % x for x in G0[sel]))

P('\n  widths tied to ell(k) (w = c ell(k), self-consistent scale of a wall), r0 = 250 and 400 kpc:')
for k in KS:
    ell = ell_of_K(k * KU)
    for r0 in (250, 400):
        line = []
        for c in (0.5, 1.0, 2.0, 3.0):
            b = wall_balance(r0, c * ell, lambda r: 0.0 * r)
            line.append('w=%.1f ell: F=%.3f (kB1=%.3f)' % (c, 0.5 + (k * b['B'] + b['C'] - b['Jc']) / PI0, k * b['B'] / PI0))
        P('   k=%.3f r0=%d : ' % (k, r0) + ' ; '.join(line))

# ---------------- C. self-consistent shooting without conserved activity ----------------
P('\n## C. shooting a stationary MW domain with mu = 0 (v27 action, fixed law charge): expect no solution')
prof = mw_law_profile()
for k in KS:
    s = shoot_K(0.0, k * KU, prof=prof, nscan=40, nbis=40, max_step=min(2.0, 2.0 * np.sqrt(k) + 0.3))
    P('  k = %.3f : stationary monotone domain found: %s' % (k, s['ok']))
P('  (for comparison, with the conserved-activity multiplier of track C the same shooting finds domains for mu >~ 0.6 Pi0 ;'
  ' the multiplier is exactly the outward gain the v27 lacks: mu = Pi0/2 + B + field + latent tail, 1234/1237)')
for k in KS:
    for mu in (0.4, 0.5, 0.6, 0.7):
        s = shoot_K(mu * PI0, k * KU, prof=prof, nscan=40, nbis=40, max_step=min(2.0, 2.0 * np.sqrt(k) + 0.3))
        extra = ''
        if s['ok']:
            st = domain_terms(s, k * KU, prof)
            extra = ' R_h = %.0f kpc, B = %.3f Pi0' % (st['Rh'], st['B'] / PI0)
        P('  k = %.3f, mu = %.2f Pi0 : found %s%s' % (k, mu, s['ok'], extra))

# ---------------- D. independent check of the identity ----------------
P('\n## D. identity check at k = 1: F (balance) vs int(-lam\') J dr (independent local-gain integral)')
for r0, w in ((180, 100), (250, 300), (180, 600), (100, 25)):
    b = wall_balance(r0, w, lambda r: 0.0 * r)
    P('  r0=%d w=%d : F - Pi0/2 = %.4f Pi0 ; FJ = %.4f Pi0 ; F incl. Pi0/2 = %.4f'
      % (r0, w, b['F'] / PI0, b['FJ'] / PI0, 0.5 + b['F'] / PI0))

open(OUT, 'w').write('\n'.join(out) + '\n')
