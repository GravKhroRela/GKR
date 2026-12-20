"""1250 / V - Q1-Q2: does the trapped labelled charge push the wall ?

A. Pressure of each term of the action at fixed inventory (Euler relation P = rho e'(rho) - e):
   latent heat (linear), contact (quadratic), quantum (Madelung), and the magnetic analogue (B^2/8pi).
B. A wall receding INTO the trapped labelled charge (MW, N fixed, charge in exact equilibrium, k = 0.3):
   latent push L, over-support Jc, constraint C, Laplace B, net F (identity) and FJ (local check), r_c, q_max, V/V_law.
C. Magnitudes: contact pressure and quantum pressure at the wall ; warm trapped charge needed at 410-460 kpc.
D. Area law (the only hard 'pressure' of the trapped charge): R_A = sqrt(G N / a0) and the speed it implies.
Run: python3 -I -B v1_trapped.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1250/V')
from lib1250 import *

OUT = '/home/claude/gkr/dossier_1250/V/v1_trapped_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

PI0SI = PI0 * UNIT_P
P('# 1250 V - v1 ; PI0 = %.3e J/m3 = %.4e Msun (km/s)^2/kpc^3 ; rho_nais = PI0/sig*^2 = %.3e Msun/kpc^3 = %.3e kg/m3'
  % (PI0SI, PI0, RHO_NAIS, RHO_NAIS * MSUN_KPC3_SI))
P('# MW: M_b = 6e10, r_ex = 180 kpc, labelled inventory N = %.4e Msun' % N_MW)

# ---------------- A. Euler relation ----------------
P('\n## A. pressure at fixed inventory, P = rho de/drho - e (numerical derivative), at rho = rho_nais, lam = 1')
kap = 0.1                                    # kpc^2
rho = RHO_NAIS
def euler(e, x, h=1e-6):
    d = (e(x * (1 + h)) - e(x * (1 - h))) / (2 * x * h)
    return x * d - e(x)
terms = {
    'latent heat   e = -sig*^2 rho            ': lambda x: -SIGS**2 * x,
    'contact       e = +2piG kappa rho^2       ': lambda x: 2 * np.pi * G * kap * x**2,
}
for name, e in terms.items():
    P('  %s : e = %+.3e PI0 ; P = %+.3e PI0' % (name, e(rho) / PI0, euler(e, rho) / PI0))
P('  magnetic analogue e = B^2/8pi at fixed flux (B ~ 1/area): P = B^2/8pi = +e  (quadratic => pressure)')
P('  => a LINEAR gain (latent heat) has zero pressure at fixed inventory: compressing the labelled charge raises')
P('     sig*^2 rho but not sig*^2 N, so the domain energy does not depend on the volume through it. [D]')

# ---------------- B. receding wall into the trapped charge ----------------
k = 0.3; K = k * KU
prof = law_profile(N_MW, MW)                 # lam = 1 law with N fixed (r_c = 180)
rr = np.array([50., 80., 100., 150.])
Vlaw = np.sqrt(G * (np.interp(rr, prof['r'], prof['M']) + MW.Mb * rr**2 / (rr + MW.ab)**2) / rr)
P('\n## B. wall receding into the trapped labelled charge: MW, N fixed, k = %.1f (ell = %.0f kpc), units PI0' % (k, ell_of_K(K)))
P('   F = 1/2 + B + C - Jc (identity) ; FJ = local check ; L = latent push on the charge in the wall ;')
P('   FJ = fP + fQ + fK - L  (penalty, field, gradient, latent).  V/V_law at 80/100/150 kpc.')
for w in (100.0, 300.0, 600.0):
    P('  w = %.0f kpc' % w)
    P('    r0    R_h    r_c   q(r_c)/a0     L      Jc      C      B      F       FJ      fP    fQ     fK     V/V_law(80,100,150)')
    for r0 in (600., 400., 250., 180., 150., 120., 100., 80., 60., 40., 20., 5.):
        t = path_terms(r0, w, K=K)
        v = np.interp(rr, t['r'], t['Vc']) / Vlaw
        P('  %5.0f %6.0f %6.1f   %.4f  %6.2f %7.2f %6.2f %6.2f %7.2f %7.2f %6.2f %6.2f %6.2f   %.2f %.2f %.2f'
          % (r0, t['Rh'], t['rc'], t['qmax'], t['L'], t['Jc'], t['C'], t['B'], t['F'], t['FJ'], t['fP'], t['fQ'],
             t['fK'], v[1], v[2], v[3]))
P('  reading: L (the latent heat that the protocol expects to push) appears as soon as the wall reaches the charge and')
P('  grows to several PI0, but F never drops by L: the identity F = 1/2 + B + C - Jc contains no latent term.')
P('  The only outward term is Jc (over-support), and Jc > 0 means V\'(q) > g_b: the law is broken where it acts.')
open(OUT, 'w').write('\n'.join(out) + '\n')

# ---------------- C. magnitudes ----------------
P('\n## C. magnitudes at the wall (MW, law charge extended to radius R, rho_law = V_f^2/(4piG R^2))')
VF = (G * 6e10 * A0)**0.25
P('  V_f(law) = %.1f km/s' % VF)
for R in (180., 300., 410., 460.):
    rl = VF**2 / (FOURPIG * R**2)
    Pc = 2 * np.pi * G * kap * rl**2
    qb = VF**2 / R
    s2 = (PI0 / 2) / rl                     # dispersion such that rho s^2 = PI0/2 (penalty only)
    s2b = (PI0 / 2 + qb**2 / (2 * FOURPIG)) / rl   # cover the cold-charge edge deficit Pi + q_b^2/8piG
    P('  R = %3.0f kpc: rho_law = %.3e Msun/kpc3 (= %.1f rho_nais, sig*^2 rho = %.2f PI0) ; contact P = %.1e PI0 ;'
      ' q_b^2/8piG = %.2f PI0 ; warm charge s = %.0f km/s (tau = 2s^2/V^2 = %.2f) ; with q_b term s = %.0f km/s (tau = %.2f)'
      % (R, rl, rl / RHO_NAIS, SIGS**2 * rl / PI0, Pc / PI0, qb**2 / (2 * FOURPIG) / PI0, np.sqrt(s2), 2 * s2 / VF**2,
         np.sqrt(s2b), 2 * s2b / VF**2))
rho_c = np.sqrt((PI0 / 2) / (2 * np.pi * G * kap))
Rc = VF / np.sqrt(FOURPIG * rho_c)
P('  contact pressure = PI0/2 needs rho = %.3e Msun/kpc3 (%.0f rho_nais), i.e. the law density at r = %.1f kpc' % (rho_c, rho_c / RHO_NAIS, Rc))
hbar, eV = 1.0546e-34, 1.78266e-36
for mc2 in (6e-3, 1.2e-2):
    hm = hbar / (mc2 * eV)                   # m^2/s
    L_m = 100 * KPC_M
    rl = VF**2 / (FOURPIG * 410.**2) * MSUN_KPC3_SI
    Pq = hm**2 / L_m**2 * rl                 # ~ hbar^2 rho / (m^2 L^2), J/m3
    P('  quantum (Madelung) pressure, m c^2 = %.0e eV, gradient length 100 kpc, rho_law(410): %.1e PI0' % (mc2, Pq / PI0SI))
open(OUT, 'w').write('\n'.join(out) + '\n')

# ---------------- D. area law ----------------
P('\n## D. area law: the trapped charge stops being compressible only at q = a0: R_A = sqrt(G N/a0)')
for name, Mb, rex, mw in (('MW', 6e10, 180., True), ('1e11', 1e11, 254., False), ('3e10', 3e10, 137., False),
                          ('M33-like 8.6e9', 8.6e9, 121., False), ('LMC-like 3.2e9', 3.2e9, 107., False),
                          ('dwarf 1e9', 1e9, 80., False), ('dwarf 1e8', 1e8, 40., False)):
    bar, N = galaxy(Mb, rex, mw)
    RA = area_radius(N)
    Vf = (G * Mb * A0)**0.25
    VA = np.sqrt(G * (N + Mb) / RA)
    P('  %-16s N = %.2e  r_ex = %4.0f  R_A = %6.1f kpc (R_A/r_ex = %.2f)  V_c(R_A) = %5.0f km/s = %.2f V_f'
      % (name, N, rex, RA, RA / rex, VA, VA / Vf))
P('  a field threshold q_c instead of a0 gives R = sqrt(G N/q_c): 410-460 kpc for the MW needs q_c = %.4f-%.4f a0'
  % (G * N_MW / 460.**2 / A0, G * N_MW / 410.**2 / A0))
open(OUT, 'w').write('\n'.join(out) + '\n')
