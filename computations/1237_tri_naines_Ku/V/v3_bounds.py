"""1237 / V - Q3 and Q5: what K_u enters, as a function of k = K_u/K_u,v27 (Pi0, sigma*, kappa unchanged).

Closed forms (v27 / 1232 / 1234):
  V_inf^2 = 2 G K / (pi sig*^2) ; ell = sqrt(K/Pi0) ; R_eq,min(track C) = 1.25 ell ; Q_min = 8.22 ell^3
  nugget number N = sig*^4/(4 pi G K) = sig*^2/(2 pi^2 V_inf^2) ; phonon coupling 43-270 in the MW at k = 1 (scales 1/k)
  local coherence length sqrt(K/sig*^2 rho) = pi sqrt2 (V_inf/V) r in an isothermal halo
  1173 relation kappa_1173 = (2/27) sig*^2 V_inf^2 / a0^2  (<=> K = (3 pi^2/4) kappa eps_Lambda)
  minimum birth radius of a uniform domain far from charge: sqrt2 ell (rho/rho_nais - 1)^(-1/2)
  latent-heat force in the K_u layer / gravity ~ sig*^2 / (pi sqrt2 V V_inf)  (1110: ~850/V at k = 1)
  satellite bound (Poincare, separable): V_s < 4 sqrt2 pi sig* V_inf / V_h
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1237/V')
from lib1237 import *

out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

EPS_L = (6 * A0)**2 / FOURPIG
P('# check: K_u,v27 = %.4e Msun(km/s)^2/kpc ; (3 pi^2/4) kappa eps_L with kappa = 0.1 : %.4e (ratio %.3f)'
  % (KU, 0.75 * np.pi**2 * 0.1 * EPS_L, KU / (0.75 * np.pi**2 * 0.1 * EPS_L)))
# NFW birth activity (1234 v4, z = 0, field cost ignored)
Mh = np.array([1e10, 1e11, 1e12, 3e12]); Qb = np.array([1.79e6, 1.98e7, 2.21e8, 7.02e8])
sl = np.polyfit(np.log10(Mh), np.log10(Qb), 1)

P('\n  k      K[J/m]   V_inf  ell   R_eq,min  Q_min[kpc^3]  M200 with Q_birth=Q_min   N_nugget  phonon coupl.  kappa_1173  '
  'force/grav(V=60)  sat bound V_s<  birth radius(rho=2rho_nais)')
for k in (1.0, 0.65, 0.422, 0.3, 0.2, 0.185, 0.1):
    K = k * KU; Vi = vinf_of_K(K); ell = ell_of_K(K)
    Qmin = 8.22 * ell**3
    Mself = 10**((np.log10(Qmin) - sl[1]) / sl[0])
    N = SIGS**2 / (2 * np.pi**2 * Vi**2)
    kap = (2 / 27) * SIGS**2 * Vi**2 / A0**2
    fg = SIGS**2 / (np.pi * np.sqrt(2) * 60 * Vi)
    Vb = 4 * np.sqrt(2) * np.pi * SIGS * Vi / 200.0
    P('  %.3f  %.2e  %5.2f  %4.0f  %5.0f    %.2e      %.1e                 %6.1f   %4.0f-%4.0f   %.4f      %5.1f          %4.0f         %4.0f kpc'
      % (k, k * 4e29, Vi, ell, 1.25 * ell, Qmin, Mself, N, 43 / k, 270 / k, kap, fg, Vb, np.sqrt(2) * ell))

P('\n  layer thickness pi sqrt2 (V_inf/V) r, in units of r:')
for k in (1.0, 0.422, 0.2):
    Vi = vinf_of_K(k * KU)
    P('  k = %.3f: V = 30: %.2f r ; V = 60: %.2f r ; V = 120: %.2f r ; V = 200: %.2f r'
      % (k, *(np.pi * np.sqrt(2) * Vi / V for V in (30, 60, 120, 200))))

P('\n  small-halo polarisation speed (v27: 23-27 km/s at V_inf = 16.5, ratio 1.39-1.64 from cores/edges):')
for k in (1.0, 0.422, 0.2):
    Vi = vinf_of_K(k * KU)
    P('  k = %.3f: ~%.0f-%.0f km/s' % (k, 23 / 16.5 * Vi, 27 / 16.5 * Vi))

P('\n  LMC (V_s = 92 km/s, V_h = 200): analytic bound requires V_inf > %.1f km/s (k > %.3f) ;'
  ' 1106 joint-cost numerics (margin 4.8-5.4) require k > 0.185-0.208' % (92 * 200 / (4 * np.sqrt(2) * np.pi * SIGS),
                                                                       (92 * 200 / (4 * np.sqrt(2) * np.pi * SIGS) / vinf_of_K(KU))**2))
open('/home/claude/gkr/dossier_1237/V/v3_bounds_out.txt', 'w').write('\n'.join(out) + '\n')
