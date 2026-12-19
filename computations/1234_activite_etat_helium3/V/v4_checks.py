"""1234 / V - Q3/Q5 bookkeeping for track C (conserved activity).

 (a) birth radius of inherited halos (where the charge density reaches rho_birth = PI0(z)/sig*^2, no field cost:
     generous), singular isothermal formula of v27 and NFW (Dutton-Maccio), versus the minimal held volume.
 (b) volume fraction f of domains if every polarised galaxy has R_eq >= R_min (number densities are assumptions).
 (c) clock excess on the fond K_fond = K0 [1 + f/(2-f)].
 (d) bounds recalled: uniform gain on all activity < PI0(1/2 - 1/25.1) ; label gain < PI0(1 - 1/25.1) (far spinodal).
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1234/V")
import numpy as np
from scipy.optimize import brentq
from lib1234 import PI0, SIGS, ELL, G
from lib1229 import NFW, Ez, Pi0, rhocrit, LKH, C_KMS, H0_KPC, FB, h

out = []
P = lambda *a: (out.append(' '.join(str(x) for x in a)), print(out[-1]))

coef = 2 * SIGS / (3 * np.sqrt(LKH) * C_KMS)
P('(a) singular-isothermal birth radius r_nais = %.4f V/H(z)  [v27]' % coef)
for z in (0.0, 0.5, 1.0):
    Hz = H0_KPC * Ez(z)
    P('   z=%.1f : ' % z + ' ; '.join('V=%d: %.0f kpc' % (v, coef * v / Hz) for v in (20, 30, 50, 80, 120, 170, 200)))
P('   NFW halos (charge = (1-f_b) rho_NFW >= PI0(z)/sig*^2, field cost ignored):')
for z in (0.0, 0.5, 1.0):
    for M in (1e10, 1e11, 1e12, 3e12):
        H = NFW(M, z)
        rb = Pi0(z) / SIGS**2
        f = lambda r: (1 - FB) * H.rho(r) - rb
        rn = brentq(f, 1e-3 * H.R200, 50 * H.R200)
        Q = 4 * np.pi / 3 * rn**3
        P('   z=%.1f M200=%.0e : R200 = %4.0f kpc, V200 = %3.0f km/s, r_birth = %4.0f kpc = %.2f R200, Q_birth = %.2e kpc^3'
          % (z, M, H.R200, H.V200, rn, rn / H.R200, Q))

P('(b) domain volume fraction f = n (4pi/3) R_eq^3 if every polarised galaxy needs R_eq >= R_min')
for Rmin in (437, 600, 800):
    P('   R_min = %d kpc : ' % Rmin + ' ; '.join('n = %.2f Mpc^-3 -> f = %.3f' % (n, n * 4 * np.pi / 3 * (Rmin / 1e3)**3)
                                              for n in (0.01, 0.03, 0.1, 0.3)))
P('   (number densities of galaxies hosting domains: assumptions, not measured here)')

P('(c) clock excess on the fond: K_fond/K0 - 1 = f/(2-f) : ' + ' ; '.join('f=%.2f: %.3f' % (f, f / (2 - f)) for f in (0.01, 0.05, 0.1, 0.2)))

P('(d) bounds: uniform gain on all activity < PI0 (1/2 - 1/25.1) = %.3f PI0 ; label gain < PI0 (1 - 1/25.1) = %.3f PI0'
  % (0.5 - 1 / 25.1, 1 - 1 / 25.1))
P('   ell = %.0f kpc ; Q_min(empty) = 3.49e8 kpc^3 = %.2f ell^3 (R_eq = %.2f ell)' % (ELL, 3.49e8 / ELL**3, 437 / ELL))

open('/home/claude/gkr/dossier_1234/V/v4_checks_out.txt', 'w').write('\n'.join(out) + '\n')
