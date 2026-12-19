"""1240 / V - Q4: coherence checks for k = K_u/K_u,v27 ~ 0.12-0.2 with track C.

(a) leak of a held domain's activity into neighbouring unlabelled charge (filaments of the web):
    lam = 0 is unstable for label k where  sig*^2 rho > Pi - mu + [V(q) + q^2]/4piG   (multiplier mu of the domain)
    -> rho_leak / rhobar(z) ; and the smallest filament radius for which the activated tube grows
       (linear Dirichlet problem on a cylinder): R_f > 2.405 (sqrt2/pi) ell(z) sqrt(Pi/(mu - m_f)).
(b) numbers that scale with K_u: nugget number, layer thickness, small-halo speed.
(c) Aquarius, CVnIdwA (Read et al. 2019 M200) : Hardy thresholds (1237) and birth activity vs Q_min.
(d) volume fraction of domains and clock excess.
Run: python3 -I v4_coherence.py
"""
import sys
for p in ('/home/claude/gkr/dossier_1240/V', '/home/claude/gkr/dossier_1229/V', '/home/claude/gkr/dossier_1231/V',
          '/home/claude/gkr/dossier_1230/V', '/home/claude/gkr/dossier_1239/V'):
    sys.path.insert(0, p)
import numpy as np
from scipy.optimize import brentq
from lib1240 import PI0, KU, SIGS, G, FOURPIG, A0, V, vinf_of_K, ell_of_K
from lib1229 import Ez, NFW, Pi0, FB

out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

RB0 = PI0 / (25.1 * SIGS**2)          # rhobar today
N_MW = 1.21e12

P('=== (a) leak threshold of a held domain (MW charge field q = G N/r^2), rho_leak / rhobar(z) ===')
P('  web percolation threshold (Einasto+2018, quoted by v27): 5-8 rhobar (z <= 1)')
for z, Nz in ((0.0, N_MW), (1.0, 0.5 * N_MW)):
    Piz = PI0 * Ez(z)**2
    rbz = RB0 * (1 + z)**3
    P('  z = %.1f (Pi/sig*^2 rhobar = %.1f, N = %.2e):' % (z, Piz / (SIGS**2 * rbz), Nz))
    for muf in (0.70, 0.80, 0.84, 0.88):
        row = []
        for r in (300, 400, 550, 700, 1000, 1e9):
            q = G * Nz / r**2
            f = (V(q) + q**2) / FOURPIG
            row.append((Piz * (1 - muf) + f) / (SIGS**2 * rbz))
        P('    mu = %.2f Pi : r = 300/400/550/700/1000 kpc/far : %s' % (muf, ' / '.join('%.1f' % x for x in row)))
P('  smallest filament radius whose activation by a held domain grows (far field, z = 0 and 1):')
for k in (0.2, 0.12):
    for z in (0.0, 1.0):
        ellz = ell_of_K(k * KU) / Ez(z)
        rr = PI0 * Ez(z)**2 / (SIGS**2 * RB0 * (1 + z)**3)      # Pi/sig^2 rhobar
        for muf in (0.80, 0.84):
            row = []
            for rf in (5.0, 8.0):
                mf = 1 - rf / rr                                   # m_f/Pi = 1 - rho_f/(Pi/sig^2)
                d = muf - mf
                row.append('rho_f=%g: %s' % (rf, ('R_f > %.0f kpc' % (2.405 * np.sqrt(2) / np.pi * ellz / np.sqrt(d))) if d > 0 else 'stable'))
            P('    k=%.2f z=%.0f ell(z)=%.0f kpc mu=%.2f Pi: %s' % (k, z, ellz, muf, ' ; '.join(row)))

P('\n=== (b) quantities that scale with K_u ===')
for k in (1.0, 0.2, 0.12):
    Vi = vinf_of_K(k * KU)
    P('  k=%.2f: V_inf=%.2f km/s ell=%.0f kpc ; nugget number sig*^4/4piGK = %.1f ; phonon coupling %.0f-%.0f ;'
      ' layer pi sqrt2 (V_inf/V) r: V=60 -> %.2f r, V=120 -> %.2f r ; small-halo polarisation speed ~%.0f-%.0f km/s'
      % (k, Vi, ell_of_K(k * KU), SIGS**4 / (FOURPIG * k * KU), 43 / k, 270 / k, np.pi * np.sqrt(2) * Vi / 60,
         np.pi * np.sqrt(2) * Vi / 120, 23 / 16.5 * Vi, 27 / 16.5 * Vi))

P('\n=== (c) Aquarius and CVnIdwA ===')
for nm, vsp, M200 in (('Aquarius', 10.8, 0.68e9), ('CVnIdwA', 14.4, 1.7e9), ('WLM', 24.4, 8.3e9), ('DDO 154', 28.3, 12.6e9)):
    H = NFW(M200)
    rn = brentq(lambda r: (1 - FB) * H.rho(r) - PI0 / SIGS**2, 1e-3 * H.R200, 50 * H.R200)
    Qb = 4 * np.pi / 3 * rn**3
    P('  %-9s V_inf,sp = %.1f km/s (1237) -> polarisable for k < %.2f ; M200 = %.2e : Q_birth = %.2e kpc^3 ;'
      ' Q_min = %.2e (k=0.2), %.2e (k=0.12) -> ratio %.4f / %.4f'
      % (nm, vsp, (vsp / vinf_of_K(KU))**2, M200, Qb, 8.22 * ell_of_K(0.2 * KU)**3, 8.22 * ell_of_K(0.12 * KU)**3,
         Qb / (8.22 * ell_of_K(0.2 * KU)**3), Qb / (8.22 * ell_of_K(0.12 * KU)**3)))

P('\n=== (d) volume fraction f = n (4 pi/3) R_eq^3 and clock excess f/(2-f) (densities assumed) ===')
for Req in (420.0, 460.0, 560.0):
    P('  R_eq = %.0f kpc: ' % Req + ' ; '.join('n=%.2f/Mpc^3: f=%.3f (excess %.3f)' % (n, n * 4 * np.pi / 3 * (Req / 1e3)**3,
                                                                                    n * 4 * np.pi / 3 * (Req / 1e3)**3 / (2 - n * 4 * np.pi / 3 * (Req / 1e3)**3))
                                              for n in (0.01, 0.03, 0.1, 0.3)))
open('/home/claude/gkr/dossier_1240/V/v4_coherence_out.txt', 'w').write('\n'.join(out) + '\n')
