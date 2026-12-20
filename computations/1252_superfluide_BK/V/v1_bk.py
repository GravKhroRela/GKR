"""1252 / V - Q1: Berezhiani-Khoury core radius, checked and scaled.

(a) Lane-Emden n = 1/2: first zero xi_1 (BK 2015 quote 2.75).
(b) BK 2015 eq. 45: R = 45 kpc (M_DM/1e12)^{1/5} (m/eV)^{-6/5} (Lambda/meV)^{-2/5}; fiducial m = 0.6 eV, Lambda = 0.2 meV.
    -> parameters needed for R = 410-460 kpc (MW, M_DM ~ 1e12), and R for LMC/M33/dwarf halos at fixed parameters.
(c) BFK 2018 eq. 22: R_T <= 310 kpc (m/eV)^{-8/7} (M/1e12)^{1/7} (sigma/m / cm^2 g^-1)^{2/7}.
(d) radii in units of r_ex (Kravtsov inventory, v27/1240) and of R200.
Run: python3 -I -B v1_bk.py
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1252/V')
import numpy as np
from scipy.integrate import solve_ivp
from lib1252 import NFW

out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

# (a) Lane-Emden n = 1/2
def le(xi, y, n=0.5):
    th, dth = y
    return [dth, -max(th, 0.0)**n - 2 * dth / xi]
ev = lambda xi, y: y[0]; ev.terminal = True; ev.direction = -1
x0 = 1e-6
sol = solve_ivp(le, [x0, 10], [1 - x0**2 / 6, -x0 / 3], events=ev, rtol=1e-11, atol=1e-13)
P('(a) Lane-Emden n=1/2 first zero xi_1 = %.4f (BK 2015: ~2.75)' % sol.t_events[0][0])

# (b) BK core radius
def R_BK(M, m, Lam): return 45.0 * (M / 1e12)**0.2 * m**-1.2 * Lam**-0.4
P('\n(b) BK 2015 eq.45: fiducial (m=0.6 eV, Lambda=0.2 meV), M_DM=1e12 -> R = %.0f kpc (paper: ~158)' % R_BK(1e12, 0.6, 0.2))
for Rt in (410, 460):
    # at Lambda = 0.2 meV, solve for m ; at m = 0.6 solve for Lambda
    m_need = (Rt / (45.0 * 0.2**-0.4))**(-1 / 1.2)
    L_need = (Rt / (45.0 * 0.6**-1.2))**(-1 / 0.4)
    P('    R = %d kpc for M_DM=1e12 needs m = %.3f eV (Lambda=0.2 meV) or Lambda = %.4f meV (m=0.6 eV)' % (Rt, m_need, L_need))

# objects: M_DM ~ M200 (inherited), r_ex from v27/1240 (Kravtsov)
objs = [('Voie lactee', 1.2e12, 180.0), ('Grand Nuage isole', 1.6e11, 107.0), ('M33 (2.5e11)', 2.5e11, 121.0),
        ('M33 (4.3e11)', 4.3e11, 121.0), ('naine 1e10', 1e10, 40.0), ('naine 7e10', 7e10, 80.0), ('Aquarius 6.8e8', 6.8e8, 15.0)]
m_cal = (435 / (45.0 * 0.2**-0.4))**(-1 / 1.2)
P('\n    BK radius with parameters calibrated on the MW at 435 kpc (m=%.3f eV, Lambda=0.2 meV), and fiducial:' % m_cal)
P('    %-20s %9s %8s %10s %10s %8s %10s' % ('objet', 'M_DM', 'R200', 'R_fid', 'R_cal', 'r_ex', 'R_cal/r_ex'))
for nm, M, rex in objs:
    R200 = NFW(M).R200
    P('    %-20s %9.2e %8.0f %10.0f %10.0f %8.0f %10.2f' % (nm, M, R200, R_BK(M, 0.6, 0.2), R_BK(M, m_cal, 0.2), rex, R_BK(M, m_cal, 0.2) / rex))

# (c) BFK thermal radius
def RT(M, m, sm): return 310.0 * m**(-8 / 7) * (M / 1e12)**(1 / 7) * sm**(2 / 7)
P('\n(c) BFK 2018 eq.22 (upper bound on R_T): ')
for m, sm in ((0.6, 1.0), (1.0, 1.0), (0.6, 0.1), (2.0, 1.0)):
    P('    m=%.1f eV, sigma/m=%.1f cm2/g: R_T(1e12) <= %.0f kpc ; R_T(1e10) <= %.0f kpc ; ratio M^{1/7} over 1e12->1e10 = %.2f'
      % (m, sm, RT(1e12, m, sm), RT(1e10, m, sm), (1e-2)**(1 / 7)))
for Rt in (410, 460):
    P('    R_T = %d kpc (MW, M=1.2e12) with sigma/m = 1 cm2/g needs m <= %.3f eV' % (Rt, (Rt / (310 * 1.2**(1 / 7)))**(-7 / 8)))

# (d) published MW numbers (Hossenfelder & Mistele 2020): R_NFW 65-73 kpc, R_T 67-105 kpc for M200 = 0.5-3e12
P('\n(d) Hossenfelder & Mistele 2020 (MW, M200 = 0.5-3e12): R_NFW = 65-73 kpc, R_T = 67-105 kpc '
  '-> ratio to the 410-460 kpc target: %.2f-%.2f' % (65 / 460, 105 / 410))
P('    BFK 2018 IC 2574: R_NFW = 40-47 kpc, R_T = 49-67 kpc (R200 = 57-96 kpc); toy 1e10 disk: R_NFW = 52, R_T = 60 kpc')

open('/home/claude/gkr/dossier_1252/V/v1_bk_out.txt', 'w').write('\n'.join(out) + '\n')
