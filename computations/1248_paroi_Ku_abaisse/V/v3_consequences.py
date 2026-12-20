"""1248 / V - Q3: what changes elsewhere in the v27 when k = K_u/K_u,v27 goes from 1 to 0.125 / 0.3 / 0.42.

Every K_u-dependent quantity is a power of k (all [D] from the v27 formulas):
  V_inf = (2 G K_u / pi sig*^2)^1/2 ~ k^1/2 ; ell = (K_u/Pi0)^1/2 ~ k^1/2 ; ell H ~ k^1/2 ; N = sig*^4/(4 pi G K_u) ~ 1/k ;
  layer of lam < 1 ~ pi sqrt2 (V_inf/V) r ~ k^1/2 ; Q_min = 8.22 ell^3 ~ k^3/2 ; R_eq,min = 1.25 ell ;
  satellite margin s ~ k (1240: linear in K) ; Hardy threshold of an object: polarisable iff k < k_crit (k_crit from 1237/1247).
Object inputs are taken from 1237/1240/1247 outputs (reprises, not recomputed).
Run: python3 -I -B v3_consequences.py
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1237/V')
from lib1237 import G, FOURPIG, SIGS, PI0, KU, ell_of_K, vinf_of_K
import numpy as np

OUT = '/home/claude/gkr/dossier_1248/V/v3_consequences_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

H0 = 67.4 / 977.8                      # 1/Gyr -> km/s/kpc: H0 in km/s/kpc = 67.4e-3
H0_kmskpc = 67.4e-3
KS = (1.0, 0.42, 0.3, 0.125)
P('# K_u-dependent quantities  (K_u,v27 = %.3e Msun (km/s)^2/kpc = 4e29 J/m)' % KU)
P('  k        V_inf[km/s]  ell[kpc]  ell*H0[km/s]  N=sig^4/4piGK  R_eq,min=1.25ell  Q_min=8.22ell^3[kpc^3]  layer/r at V=60, 120 km/s')
for k in KS:
    K = k * KU
    Vi, ell = vinf_of_K(K), ell_of_K(K)
    P('  %.3f    %6.2f      %6.1f     %6.2f        %6.1f          %6.0f            %.3e            %.2f, %.2f'
      % (k, Vi, ell, ell * H0_kmskpc, SIGS**4 / (FOURPIG * K), 1.25 * ell, 8.22 * ell**3,
         np.pi * np.sqrt(2) * Vi / 60, np.pi * np.sqrt(2) * Vi / 120))
P('  check N = sig*^2/(2 pi^2 V_inf^2) at k = 1: %.2f' % (SIGS**2 / (2 * np.pi**2 * vinf_of_K(KU)**2)))

P('\n# derived thresholds (v27 numbers x k^1/2)')
for k in KS:
    s = np.sqrt(k)
    P('  k=%.3f: cluster-member threshold 30-55 -> %.1f-%.1f km/s ; early small-halo polarisation 23-27 -> %.1f-%.1f km/s ;'
      ' phonon coupling 43-270 -> %.0f-%.0f ; Hardy halo threshold V_inf %.1f' % (k, 30 * s, 55 * s, 23 * s, 27 * s, 43 / k, 270 / k, 16.62 * s))

P('\n# Hardy thresholds of isolated objects (polarisable iff k < k_crit ; k_crit from 1237/1247)')
kc = [('Aquarius (Read profile)', 0.42, 0.42), ('Aquarius (law charge)', 0.58, 0.62), ('CVnIdwA', 0.75, 0.75),
      ('Leo T (if polarised)', 0.24, 0.26), ('Tucana (if polarised)', 0.29, 0.31), ('Antlia B (if polarised)', 0.38, 0.39),
      ('Cetus (if polarised)', 0.62, 0.62), ('Leo A', 0.96, 1.06), ('SagDIG', 1.0, 1.07), ('UGC 7577 / CamB (SPARC)', 0.47, 0.57),
      ('WLM .. NGC 2366 (Read)', 2.2, 3.7), ('rest of SPARC', 1.2, 99)]
P('  object                       k_crit       ' + '  '.join('k=%.3f' % k for k in KS))
for nm, a, b in kc:
    P('  %-28s %.2f-%.2f    ' % (nm, a, b) + '  '.join('%-7s' % ('pol.' if k < a else ('dust' if k > b else 'edge')) for k in KS))
P('  dust objects that must stay dust if OUTSIDE every host domain (dust iff k > k_crit):')
for nm, a, b in (('Leo T (dust reading)', 0.24, 0.49), ('Phoenix (dust, sigma 3.7 err above law)', 0.41, 0.83)):
    P('  %-40s k_crit %.2f-%.2f : ' % (nm, a, b) + '  '.join('k=%.3f %s' % (k, 'dust ok' if k > b else ('FAILS' if k < a else 'edge')) for k in KS))

P('\n# satellite margins s(k) = k s(1) (dust holds iff s > 1) ; s(1) from 1240/1247')
sats = [('LMC r_J central (V 91.7)', 8.02), ('LMC r_J -1sig (72.9)', 13.56), ('LMC r_J +1sig (110.5)', 5.47), ('LMC 2 r_J central', 2.36),
        ('M33 NFW 4.3e11, law host, D 203', 3.05), ('M33 NFW 4.3e11, law host, D 220', 3.09), ('M33 4.3e11, M(<D)=1.5e12 host', 3.75),
        ('M33 4.3e11, M(<D)=1.0e12 host', 5.55), ('M33 NFW 2.5e11, law host', 4.88), ('M33 4.3e11, 2 r_J (law host)', 1.02),
        ('spheroids (Draco..Fornax)', 147.0)]
P('  satellite                            s(1)    ' + '  '.join('s(k=%.3f)' % k for k in KS))
for nm, s1 in sats:
    P('  %-36s %6.2f   ' % (nm, s1) + '  '.join('%7.2f%s' % (k * s1, ' ' if k * s1 > 1 else '*') for k in KS))
P('  (* : dust lost, the satellite would polarise inside its host)')
P('\n# K_u = (3 pi^2/4) kappa eps_Lambda (1173 coincidence, verified at 3 %% for k = 1): kappa needed = %s kpc^2 (fit 0.1)'
  % ', '.join('%.3f' % (0.1 * k) for k in KS))
open(OUT, 'w').write('\n'.join(out) + '\n')
