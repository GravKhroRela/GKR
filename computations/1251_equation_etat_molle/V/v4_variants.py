"""1251 / V - Q2-Q4: two robust obstacles, chiffres.

A. Universal EOS (any shape): the window bound P_in - P_out <= max(c_s^2) rho_in gives a minimal sound speed in the
   density band crossed by the wall, c_s,min^2 = sigma*^2 rho_coex(q_b)/rho_max ; the Jeans mass at that density.
   Every halo crosses this density band while it collapses (turnaround ~ 5.55 rhobar, virial ~ 200 rho_crit).
B. Pressure only in the active phase (lam-dependent logotrope e = -lam [A ln(rho/rho_*) + A]): the wall then needs
   p(rho_in) = A[ln(rho_in/rho_*) - 1] = sigma*^2 rho_coex(q_b) + B ; the weightless envelope needs A <= rho_max eps sigma*^2 ;
   the same term is a selection gain A[ln(rho/rho_*) + 1] : coexistence and birth densities of the background, percolation.
   Dwarfs: envelope floor rho >= 1/(1/rho_e + G M_b/(A r)) vs the law density at r_ex.
Run: python3 -I -B v4_variants.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1251/V')
from lib1251 import *
from scipy.optimize import brentq

OUT = '/home/claude/gkr/dossier_1251/V/v4_variants_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)
S2 = SIGS**2


def law_M(r, bar):
    M, q = law_cold(np.atleast_1d(np.asarray(r, float)), bar); return M


def rho_law(r, bar):
    r = float(r); rr = np.array([r * 0.999, r * 1.001]); M = law_M(rr, bar)
    return (M[1] - M[0]) / (rr[1] - rr[0]) / (4 * np.pi * r**2)


def rho_coex_q(q): return (PI0 / 2 + U1(q) / FOURPIG) / S2


def MJ(cs, rho):          # Jeans mass (pi/6) c_s^3 / (G^3/2 rho^1/2)
    return np.pi / 6 * cs**3 / (G**1.5 * np.sqrt(rho))


CASES = []
for name, N, R, r1 in (('MW Kravtsov R=410 r1=120', N_MW, 410., 120.), ('MW Kravtsov R=460 r1=120', N_MW, 460., 120.),
                       ('MW double   R=410 r1=330', law_M(360.0, MW)[0], 410., 330.), ('MW double   R=460 r1=300', law_M(360.0, MW)[0], 460., 300.)):
    qb = G * N / R**2; rc = rho_coex_q(qb)
    rmax = (N - law_M(r1, MW)[0]) / (4 * np.pi / 3 * (R**3 - r1**3))
    CASES.append((name, N, R, r1, rc, rmax, G * MW.Mb / r1))

P('## A. Universal EOS: minimal sound speed in the wall band and the Jeans mass there (B = 0, optimistic)')
for name, N, R, r1, rc, rmax, gmr in CASES:
    cs_min = np.sqrt(S2 * rc / rmax)
    P('  %-26s rho_coex = %.2f rho0, rho_max = %.2f rho0 -> c_s >= %.0f km/s somewhere in [rho_out, %.2f rho0] ; M_J(c_s_min, rho_max) = %.1e Msun, at rho_coex %.1e'
      % (name, rc / RHO0, rmax / RHO0, cs_min, rmax / RHO0, MJ(cs_min, rmax), MJ(cs_min, rc)))
P('  densities crossed by a collapsing halo: turnaround ~5.55 rhobar = %.2f rho0 ; virial 200 rho_crit = %.1f rho0 ; birth rho0 = %.1f rho_crit'
  % (5.55 * RHOBAR / RHO0, 200 * RHOCRIT0 / RHO0, RHO0 / RHOCRIT0))
P('  reference: Jeans mass of a gas at c_s = 10 km/s and rho0: %.1e Msun' % MJ(10.0, RHO0))

P('\n## B. Pressure only in the active phase: lam-dependent logotrope, e = -lam[A ln(rho/rho_*) + A]')
for name, N, R, r1, rc, rmax, gmr in CASES:
    A_max = rmax * gmr                      # weightless floor: rho_in >= A r1/(G M_b) (rho_e >> rho_in)  ->  A <= rho_max G M_b/r1
    for frac in (1.0, 0.3):
        A = frac * A_max
        rho_in = max(A / gmr, rc)           # densest allowed by the floor... take the floor value (minimal envelope)
        rho_in = A / gmr
        # wall: A [ln(rho_in/rho_*) - 1] = sig^2 rho_coex (B = 0)
        L = 1 + S2 * rc / A
        rho_s = rho_in * np.exp(-L)
        gain = lambda rho, Pi=PI0: S2 * rho + A * (np.log(rho / rho_s) + 1)
        # background: birth (gain = PI0 at zero field), coexistence (gain = PI0/2), today
        rb = brentq(lambda x: gain(x) - PI0, rho_s * 1e-3, 1e6 * RHO0)
        rco = brentq(lambda x: gain(x) - PI0 / 2, rho_s * 1e-3, 1e6 * RHO0)
        P('  %-26s A = %.3f PI0 (%.0f%% of max %.3f) : rho_in = %.2f rho0, ln(rho_in/rho_*) = %.1f ; background gain/penalty today = %.2f (v27: %.3f) ;'
          ' birth at %.2f rhobar (v27 25.1), coexistence at %.2f rhobar (v27 12.6 ; web percolation 5-8)'
          % (name, A / PI0, 100 * frac, A_max / PI0, rho_in / RHO0, L, gain(RHOBAR) / PI0, S2 * RHOBAR / PI0, rb / RHOBAR, rco / RHOBAR))
P('  dwarfs with the largest MW-compatible A (= %.3f PI0): envelope floor 1/(1/rho_e + G M_b/(A r_ex)) vs rho_law(r_ex):' % (CASES[0][5] * CASES[0][6] / PI0))
A = CASES[0][5] * CASES[0][6]
for nm, Mb, rex in (('LMC-like', 3.2e9, 107.), ('dwarf 1e9', 1e9, 80.), ('dwarf 1e8', 1e8, 40.)):
    bar, N = galaxy(Mb, rex)
    re = rho_law(rex, bar)
    floor = 1 / (1 / re + G * Mb / (A * rex))
    P('    %-9s rho_law(r_ex) = %.1f rho0 ; envelope floor = %.1f rho0 (ratio %.2f) ; uniform ball of N at the floor: R = %.0f kpc (r_ex %.0f)'
      % (nm, re / RHO0, floor / RHO0, floor / re, (3 * N / (4 * np.pi * floor))**(1 / 3), rex))
open(OUT, 'w').write('\n'.join(out) + '\n')
