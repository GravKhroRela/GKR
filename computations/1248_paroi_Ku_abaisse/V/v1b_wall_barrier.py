"""1248 / V - Q1, part B': classify the trial walls of the dense scan.

v1_wall.py found G0 = Pi0/2 + C - J_c < 0 only for walls starting at r0 = 20 kpc. There the static charge equation
    lam V'(q) - (1-lam)^2 q = g_b + sig*^2 |lam'|
has no solution with q < a0 where lam is small, and the bisection pins q at the barrier a0 (area law, V'(q) -> inf):
those are the compressed 'area-law' states (end state of the v27 collapse, ~39 kpc for the MW), not a held wall.
Here: same balance (own copy of lib1230.wall_balance) plus diagnostics:
  qmax/a0 on the charge ; residual of the charge equation ; law intact inside 50 kpc (q / q_law(g_b) at 10-50 kpc).
Run: python3 -I -B v1b_wall_barrier.py
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1237/V')
from lib1237 import *
from lib1230 import step_fields, charge_equilibrium, MW, N_MW, REX

OUT = '/home/claude/gkr/dossier_1248/V/v1b_wall_barrier_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)


def balance(r0, w, N=N_MW, bar=MW):
    rmax = r0 + w + 3000
    r = np.unique(np.concatenate([np.geomspace(0.02, 5, 1500), np.linspace(5, r0 + w + 5, 60000),
                                  np.geomspace(r0 + w + 5, rmax, 3000)]))
    lam, u, up, upp = step_fields(r, r0, w)
    lamp = (np.pi / 2) * np.sin(np.pi * u) * up
    qeq, Meq = charge_equilibrium(r, lam, lamp, bar)
    i_c = np.argmax(Meq >= N)
    M = np.where(np.arange(len(r)) < i_c, Meq, N)
    q = G * M / r**2
    rho = np.gradient(M, r, edge_order=2) / (4 * np.pi * r**2); rho[i_c:] = 0
    gb = bar.gb(r)
    B = simpson(2 * KU * up**2 / r, x=r)
    C = simpson((2 * q / r) * ((1 - lam) * dV(q) + (1 - lam)**2 * q) / FOURPIG, x=r) + U1(q[-1]) / FOURPIG
    Jc = simpson(rho * (dV(q) - gb), x=r)
    inside = np.arange(len(r)) < i_c
    qmax = q[inside].max() / A0
    sel = (r > 10) & (r < 50)
    ql = np.array([q_law(x) for x in gb[sel]])
    law_dev = np.max(np.abs(q[sel] / ql - 1))
    return dict(B=B / PI0, C=C / PI0, Jc=Jc / PI0, G0=0.5 + (C - Jc) / PI0, rc=r[i_c], qmax=qmax, law_dev=law_dev,
                Rh=r0 + w / 2)


P('# trial walls: G0 = F(k->0) and diagnostics (qmax/a0 on the charge ; max |q/q_law - 1| at 10-50 kpc ; r_c = edge of charge)')
P('  R_min(area law) = sqrt(G N / a0) = %.1f kpc for N = %.3e Msun' % (np.sqrt(G * N_MW / A0), N_MW))
P('  r0     w    R_h    r_c    qmax/a0   lawdev(10-50)   B1      C        J_c       G0      F(0.3)')
bad, good = [], []
for r0 in (20, 30, 40, 60, 90, 120, 180, 250, 400):
    for w in (5, 25, 100, 200, 300, 450, 600, 1000):
        d = balance(r0, w)
        P('  %4d %5d %6.0f %6.1f   %.4f     %.3f        %8.3f %9.3f %9.3f  %9.3f  %9.3f'
          % (r0, w, d['Rh'], d['rc'], d['qmax'], d['law_dev'], d['B'], d['C'], d['Jc'], d['G0'], d['G0'] + 0.3 * d['B']))
        (bad if d['qmax'] > 0.99 else good).append((r0, w, d['G0'], d['law_dev'], d['qmax']))
good = np.array(good); bad = np.array(bad)
P('\n  charge below the barrier (qmax < 0.99 a0): %d profiles, min G0 = %.4f Pi0 (r0 = %d, w = %d)'
  % (len(good), good[:, 2].min(), good[np.argmin(good[:, 2]), 0], good[np.argmin(good[:, 2]), 1]))
if len(bad):
    P('  charge at the barrier (qmax > 0.99 a0, area-law states): %d profiles, G0 from %.1f to %.1f Pi0 ; law deviation at 10-50 kpc: %.2f-%.2f'
      % (len(bad), bad[:, 2].min(), bad[:, 2].max(), bad[:, 3].min(), bad[:, 3].max()))
    neg = bad[bad[:, 2] < 0]
    P('  of which G0 < 0 (a root F(k) = 0 exists for small enough k): %d ; their law deviation at 10-50 kpc: %.2f-%.2f'
      % (len(neg), neg[:, 3].min() if len(neg) else np.nan, neg[:, 3].max() if len(neg) else np.nan))
open(OUT, 'w').write('\n'.join(out) + '\n')
