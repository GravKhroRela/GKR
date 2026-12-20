"""1249 / V - Q1: what the data demand of a volume gain -lam g(q) of the active vacuum.

A. Cosmic background (q = 0): exact inequalities on g(0) (local, global, non-percolation), as functions of z.
B. Identity check: with the gain also acting on the charge (V -> V - 4piG g), the stationary-sphere balance becomes
   F_g = Pi0/2 - g(0) + B + C_eff - J_eff ; for walls beyond r_ex it equals F_0 - int g(q)|lam'| dr. Checked against
   the independent local-residual integral FJ.
C. Milky Way walls (trial family of 1216/1230/1248) at k = 0.3 and 1: required mean gain on the wall, q at the wall,
   gamma required for g = gamma q^2/8piG.
D. Other objects (LMC-like, M33-like, dwarfs, as isolated galaxies): same, walls starting at r_ex, widths 0.5-3 ell(k).
E. Uniform gain: excluded (background) and unstable (F_0 decreases with R).
F. Minimal growth of g between q = 0 and the wall; criticality/SPARC inequality g(q)-g(0) <= eps q^2/8piG.
G. Smallest field of the law region (q at r_ex) for each object, compared with the field at the walls.
Run: python3 -I -B v1_bounds.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1249/V')
from lib1249 import *

OUT = '/home/claude/gkr/dossier_1249/V/v1_bounds_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

P('# 1249 V - Q1 ; PI0 = %.4e Msun(km/s)^2/kpc^3 = %.4e a0^2/4piG ; a0 = %.1f (km/s)^2/kpc' % (PI0, PI0_A0, A0))

# ---------------- A. background ----------------
P('\n## A. Background (homogeneous, q = 0): E(lam) = Pi0(z) lam/(1+lam) - lam sig^2 rhobar(z) - lam g(0)')
P('   b(z) = Pi0(z)/(sig^2 rhobar(z)) = E(z)^2/(0.0399 (1+z)^3) at alpha = 3e-6 (v27), proportional to alpha')
P('   local stability  E\'(0) > 0 : x = g(0)/Pi0(z) < 1 - 1/b ;  global (large bubbles) E(1) > E(0) : x < 1/2 - 1/b')
P('   non-percolation (v27): coexistence threshold b(1/2 - x) >= P_perc = 5-8 rhobar at z ~ 1-1.5 : x < 1/2 - P/b')
P('     z     b(3e-6)  local x<   global x<  | perc P=5: a=3e-6  a=5e-6 | P=8: a=3e-6  a=5e-6 | global, g0 const [Pi0(0)]')
for z in (0.0, 0.5, 1.0, 1.5, 3.0, 1e3):
    b = Ez(z)**2 / (0.0399 * (1 + z)**3)
    b5 = b * 5 / 3
    P('  %6g  %7.3f   %6.3f     %6.3f    |      %+6.3f   %+6.3f    |      %+6.3f  %+6.3f   |  %8.3f'
      % (z, b, 1 - 1 / b, 0.5 - 1 / b, 0.5 - 5 / b, 0.5 - 5 / b5, 0.5 - 8 / b, 0.5 - 8 / b5, Ez(z)**2 * (0.5 - 1 / b)))
P('  -> g(0) < 0.460 Pi0 today (global), 0.373 Pi0(z) at high z ; a constant g(0) is most constrained today (0.460 Pi0).')
P('  -> non-percolation: at alpha = 3e-6 there is no room at z = 1-1.5 (x < 0.00 / -0.06) ; at alpha = 5e-6, x < 0.20 (P=5).')

# ---------------- B. identity ----------------
P('\n## B. Identity check with the gain acting on the charge (MW, k = 1) [units Pi0]')
P('   gain                       r0   w   r_c    F_g      FJ      push   F_0(same r0,w)  F_0 - push')
F0ref = {}
for (r0, w) in ((250, 600), (180, 100), (300, 300)):
    F0ref[(r0, w)] = wall_balance_g(r0, w, N_MW, MW, ZERO)['F'] / PI0
for name, gain in (('const 0.3', Gain('const', g0=0.3)),
                   ('q2 gamma=0.05', Gain('q2', gam=0.05)),
                   ('step 0.2->1.2 at 0.004a0', Gain('step', g0=0.2, g1=1.2, qc=0.004 * A0, d=0.3)),
                   ('pow c=1 n=2 qr=0.01a0', Gain('pow', c=1.0, n=2.0, qr=0.01 * A0))):
    for (r0, w) in ((250, 600), (180, 100), (300, 300)):
        b = wall_balance_g(r0, w, N_MW, MW, gain)
        P('   %-26s %4d %4d %5.1f  %7.4f  %7.4f  %6.4f   %7.4f       %7.4f'
          % (name, r0, w, b['rc'], b['F'] / PI0, b['FJ'] / PI0, b['push'] / PI0, F0ref[(r0, w)], F0ref[(r0, w)] - b['push'] / PI0))
P('  -> F_g = FJ (identity exact) ; when the gain does not move the charge (r_c = 180), F_g = F_0 - int g |lam\'| exactly.')
P('     q^2 gain with gamma = 0.05 already moves r_c from 180 to ~128 kpc (law changed near r_ex).')

# ---------------- C. Milky Way walls ----------------
P('\n## C. Milky Way walls, law charge intact to r_ex = 180 kpc ; required mean gain on the wall = F_0 [Pi0]')
P('   r0    w    R_h   q(R_h)/a0   <q^2/8piG>   F_0(k=0.3)  F_0(k=1)  | gamma_req (q^2): k=0.3   k=1')
rowsC = []
for (r0, w) in ((180, 25), (180, 100), (250, 300), (180, 600), (250, 600), (180, 780), (300, 900), (400, 600)):
    b = wall_balance_g(r0, w, N_MW, MW, ZERO, K=KU)
    B1, C = b['B'] / PI0, b['C'] / PI0
    F03, F1 = 0.5 + C + 0.3 * B1, 0.5 + C + B1
    wq = b['wq2'] / PI0
    rowsC.append((r0, w, b['Rh'], b['qh'] / A0, wq, F03, F1))
    P('  %4d %4d  %5.0f   %8.5f   %9.4f    %7.3f    %7.3f   |  %8.1f  %8.1f' % (r0, w, b['Rh'], b['qh'] / A0, wq, F03, F1, F03 / wq, F1 / wq))

# ---------------- D. other objects ----------------
P('\n## D. Isolated objects: walls starting at r_ex, width w = c ell(k) ; F_0 and gamma_req')
OBJ = (('MW (6e10, 180)', 6e10, 180.0, True), ('1e11, 254', 1e11, 254.0, False), ('3e10, 137', 3e10, 137.0, False),
       ('M33-like 8.6e9, 121', 8.6e9, 121.0, False), ('LMC-like 3.2e9, 107', 3.2e9, 107.0, False),
       ('dwarf 1e9, 80', 1e9, 80.0, False), ('dwarf 1e8, 40', 1e8, 40.0, False))
summary = []
for name, Mb, rex, mw in OBJ:
    bar, N = galaxy(Mb, rex, mw)
    qex = G * N / rex**2
    P('  %s : N = %.3e Msun, q(r_ex) = %.4f a0' % (name, N, qex / A0))
    for k in (0.3, 1.0):
        ell = ell_of_K(k * KU)
        best = None; epsmin = np.inf
        for c in (0.5, 1.0, 2.0, 3.0):
            b = wall_balance_g(rex, c * ell, N, bar, ZERO, K=k * KU)
            F0 = b['F'] / PI0; wq = b['wq2'] / PI0
            P('     k=%.1f w=%.1f ell=%5.0f kpc: R_h=%5.0f q(R_h)=%.5f a0  F_0=%7.3f  <q^2/8piG>=%.4f  gamma_req=%7.1f'
              % (k, c, c * ell, b['Rh'], b['qh'] / A0, F0, wq, F0 / wq))
            if best is None or F0 < best[0]:
                best = (F0, b['Rh'], b['qh'] / A0, wq, F0 / wq)
            epsmin = min(epsmin, (F0 - 0.46) / wq)
        summary.append((name, k, qex / A0) + best + (epsmin,))
P('\n  summary (least-demanding wall of the four widths):')
P('   object                 k    q(r_ex)/a0   min F_0   R_h    q(R_h)/a0   gamma_req(q^2)   Dg_min = F_0 - 0.46')
for s in summary:
    P('   %-22s %.1f   %.4f    %7.3f  %5.0f   %.5f    %8.1f        %7.3f' % (s[0], s[1], s[2], s[3], s[4], s[5], s[7], s[3] - 0.46))

# ---------------- E. uniform gain ----------------
P('\n## E. Uniform gain g = g0: push = g0 exactly (B). Wall needs g0 = F_0 >= Pi0/2 + C + B > Pi0/2 ;')
P('   background needs g0 < Pi0/2 - sig^2 rhobar = 0.460 Pi0  -> excluded [D]. Moreover F_0 decreases with R:')
for k in (0.3, 1.0):
    ell = ell_of_K(k * KU)
    line = []
    for r0 in (180, 300, 500, 800, 1200, 2000, 4000):
        b = wall_balance_g(r0, 2 * ell, N_MW, MW, ZERO, K=k * KU)
        line.append('R_h=%.0f:%.3f' % (b['Rh'], b['F'] / PI0))
    P('   k=%.1f, w = 2 ell : F_0 = ' % k + '  '.join(line))
P('   -> a root F_0(R*) = g0 is a critical bubble (dF_0/dR < 0): R > R* expands, R < R* collapses. Unstable.')

# ---------------- F. minimal growth / criticality inequality ----------------
P('\n## F. If |eps_eff(q)| = 4piG g\'(q)/q <= eps for all q below the wall, then g(q) - g(0) <= eps q^2/8piG,')
P('   so push <= g(0) + eps <q^2/8piG>_wall, i.e. eps >= (F_0 - g(0))/<q^2/8piG>. With g(0) = 0.46 Pi0 (largest allowed):')
for s in summary:
    P('   %-22s k=%.1f : eps_min = %8.2f on the least-demanding wall, %8.2f minimised over the four widths (SPARC |eps| <~ 0.06-0.1 ; theory 1.3e-4)'
      % (s[0], s[1], (s[3] - 0.46) / s[5], s[8]))
P('   MW trial walls of C (g(0) = 0.46):')
for r in rowsC:
    P('   r0=%d w=%d R_h=%.0f : eps_min(k=0.3) = %.2f ; eps_min(k=1) = %.2f' % (r[0], r[1], r[2], (r[5] - 0.46) / r[4], (r[6] - 0.46) / r[4]))

# ---------------- G. law region vs wall fields ----------------
P('\n## G. Smallest field where the law must hold (q at r_ex, Kravtsov inventory) vs field at the walls')
for name, Mb, rex, mw in OBJ:
    bar, N = galaxy(Mb, rex, mw)
    P('   %-22s q(r_ex) = %.4f a0 ; g_b(r_ex) = %.2e a0 ; q at R = 1.25 ell (k=0.3, %.0f kpc) = %.5f a0'
      % (name, G * N / rex**2 / A0, bar.gb(rex) / A0, 1.25 * ell_of_K(0.3 * KU), G * N / (1.25 * ell_of_K(0.3 * KU))**2 / A0))

open(OUT, 'w').write('\n'.join(out) + '\n')
