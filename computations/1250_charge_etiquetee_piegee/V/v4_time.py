"""1250 / V - Q4: time. The labelled inventory is fixed at birth; Pi0(z) = Pi0 E(z)^2 changes.

1. Floor of the stationary-sphere balance, Pi0(z)/2, and ell(z) = ell0/E(z).
2. MW, k = 0.3, N fixed: least-compressed zero of F_z = F + (E(z)^2 - 1)/2 (units PI0(0)) along w at r0 = 5 kpc:
   how much compression the trapped charge needs at each z.
3. Birth density of the trapped charge vs today's penalty: sig*^2 rho_nais(z_b) / Pi0(z) = E(z_b)^2/E(z)^2.
4. Area-law radius if only the charge present at birth is labelled (v27: 1-25 % of today's charge).
Run: python3 -I -B v4_time.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1250/V')
from lib1250 import *

OUT = '/home/claude/gkr/dossier_1250/V/v4_time_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

P('## 1. floor Pi0(z)/2 and ell(z) (k = 0.3)')
for z in (0, 0.5, 1, 2, 3, 5):
    P('  z = %3.1f : E^2 = %6.2f ; floor = %6.2f PI0(0) ; ell = %5.0f kpc' % (z, Ez(z)**2, 0.5 * Ez(z)**2, ell_of_K(0.3 * KU) / Ez(z)))

P('\n## 2. MW, k = 0.3, N fixed (%.3e): least-compressed zero of F_z along w (r0 = 5, 10, 20 kpc)' % N_MW)
K = 0.3 * KU
ws = np.array([40, 60, 80, 100, 130, 160, 200, 250, 300, 350, 400, 450, 500, 600, 700, 850, 1000, 1200])
cache = {}
for r0 in (5.0, 10.0, 20.0):
    cache[r0] = [path_terms(r0, w, K=K) for w in ws]
rr = np.array([80., 100., 150.])
law = law_profile(N_MW, MW)
Mbp = MW.Mb * rr**2 / (rr + MW.ab)**2
Vl = np.sqrt(G * (np.interp(rr, law['r'], law['M']) + Mbp) / rr)
for z in (0, 0.5, 1, 2):
    dF = 0.5 * (Ez(z)**2 - 1)
    best = None
    for r0, ts in cache.items():
        F = np.array([t['F'] for t in ts]) + dF
        for i in range(len(ws) - 1):
            if F[i] * F[i + 1] < 0:
                a = F[i] / (F[i] - F[i + 1]); w = ws[i] + a * (ws[i + 1] - ws[i])
                t = path_terms(r0, w, K=K)
                if best is None or t['rc'] > best['rc']:
                    best = t
    if best is None:
        P('  z = %.1f : no zero' % z)
    else:
        v = np.interp(rr, best['r'], best['Vc']) / Vl
        P('  z = %.1f : r0 = %.0f, w = %.0f, R_h = %.0f ; r_c = %.1f kpc (law 180) ; q(r_c)/a0 = %.3f ; V/V_law(80,100,150) = %s'
          % (z, best['r0'], best['w'], best['Rh'], best['rc'], best['qmax'], ' '.join('%.2f' % x for x in v)))

P('\n## 3. trapped birth density vs the penalty of a later epoch: sig*^2 rho_nais(z_b)/Pi0(z) = E(z_b)^2/E(z)^2')
for zb in (1, 2, 4, 7):
    P('  born at z_b = %d : today %.1f ; at z = 1 %.1f   (coexistence needs 1/2; latent heat is eliminated from the wall balance)'
      % (zb, Ez(zb)**2, Ez(zb)**2 / Ez(1)**2))

P('\n## 4. area law if only the charge present at birth is labelled (fraction f of N_MW)')
for f in (0.01, 0.05, 0.25, 1.0):
    RA = area_radius(f * N_MW)
    P('  f = %.2f : R_A = %5.1f kpc ; V_c(R_A) = %.0f km/s' % (f, RA, np.sqrt(G * (f * N_MW + MW.Mb * RA**2 / (RA + MW.ab)**2) / RA)))
open(OUT, 'w').write('\n'.join(out) + '\n')
