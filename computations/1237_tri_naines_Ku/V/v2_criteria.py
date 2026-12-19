"""1237 / V - Q2: which criterion separates the classes, and with what margin?

Two class assignments:
  (v27)  'non-polarisable' = 7 dSph (no Fornax) + Aquarius + CVnIdwA ; 'polarisable' = Fornax + 6 dIrr (+ SPARC for the
         criteria SPARC has)
  (data) Read+2019 two families / v1 part B: 'dense, dust-like' = 7 dSph ; 'low-density, law-like' = 8 dIrr
         (Fornax left out: low density but a satellite).
For every scalar criterion: best single cut, misclassified count, and margin = (smallest value of the upper class) /
(largest value of the lower class) when separable (>1), else overlap.
Then: SPARC fraction above a Hardy threshold V_inf (column 5 of 1103/V out_sparc_ks_q2.txt) and the K_u window.
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1237/V')
from lib1237 import *

out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

A = list(np.load('/home/claude/gkr/dossier_1237/V/v1_partA.npy', allow_pickle=True))
D = {a['name']: a for a in A}
sats = {'UMi', 'Draco', 'Sculptor', 'Sextans', 'LeoI', 'LeoII', 'Carina', 'Fornax'}
for a in A:
    a['env'] = 1.0 if a['name'] in sats else 2.0          # 1 = satellite, 2 = isolated
    a['Mb'] = a['Mb']

crit = [('Hardy threshold V_inf,sp [km/s]', 'vsp'), ('V_max of the charge [km/s]', 'Vmax'), ('V_c(R1/2) [km/s]', 'Vc12'),
        ('R1/2 [kpc]', 'R12'), ('r_s [kpc]', 'rs'), ('edge radius R [kpc]', 'R'),
        ('rho(150pc)/rho_nais', 'nais'), ('<rho>_edge [Msun/kpc^3]', 'rhoR'), ('q(R1/2)/a0', 'q12'),
        ('M200 [Msun]', 'M200'), ('M_b [Msun]', 'Mb'), ('environment (1 sat, 2 isolated)', 'env')]


def separate(lo, hi):
    """lo, hi: values of the two classes. Return (n_mis, direction, margin)."""
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    best = None
    for sgn in (+1, -1):
        a, b = sgn * lo, sgn * hi            # want a < cut < b
        cuts = np.unique(np.concatenate([a, b]))
        cuts = np.concatenate([[cuts[0] - 1], 0.5 * (cuts[1:] + cuts[:-1]), [cuts[-1] + 1]])
        for c in cuts:
            n = int(np.sum(a > c) + np.sum(b < c))
            if best is None or n < best[0]:
                best = (n, sgn, c)
    n, sgn, c = best
    if n == 0:
        if sgn > 0:
            m = hi.min() / lo.max() if lo.max() > 0 else np.inf
        else:
            m = lo.min() / hi.max() if hi.max() > 0 else np.inf
    else:
        m = np.nan
    return n, sgn, m


for label, NP, PP in (
        ('v27 classes: NP = 7 dSph + Aquarius + CVnIdwA | P = Fornax + 6 dIrr',
         ['UMi', 'Draco', 'Sculptor', 'Sextans', 'LeoI', 'LeoII', 'Carina', 'Aquarius', 'CVnIdwA'],
         ['Fornax', 'WLM', 'DDO52', 'DDO87', 'DDO154', 'NGC2366', 'DDO168']),
        ('data classes (Read+2019 / v1 part B): dense = 7 dSph | low-density = 8 dIrr (Fornax excluded)',
         ['UMi', 'Draco', 'Sculptor', 'Sextans', 'LeoI', 'LeoII', 'Carina'],
         ['WLM', 'DDO52', 'DDO87', 'DDO154', 'NGC2366', 'DDO168', 'Aquarius', 'CVnIdwA'])):
    P('\n## ' + label)
    P('  criterion                              misclassified  sense        margin (separable)   NP range | P range')
    for name, key in crit:
        lo = [D[n][key] for n in NP]; hi = [D[n][key] for n in PP]
        n, sgn, m = separate(lo, hi)
        P('  %-38s %3d          %-11s  %-18s  [%.3g, %.3g] | [%.3g, %.3g]'
          % (name, n, 'P higher' if sgn > 0 else 'P lower', ('x%.2f' % m) if n == 0 else 'overlap',
             min(lo), max(lo), min(hi), max(hi)))

# ---------------- SPARC thresholds ----------------
sp = []
for line in open('/home/claude/gkr/dossier_1103/V/out_sparc_ks_q2.txt'):
    f = line.split()
    if len(f) >= 6:
        try:
            sp.append((f[0], float(f[2]), float(f[5])))
        except ValueError:
            pass
vs = np.array([x[2] for x in sp])
P('\n## SPARC Q1-2 (n = %d): Hardy threshold V_inf,sp per galaxy (1103/V construction)' % len(vs))
P('  lowest: ' + ', '.join('%s %.1f' % (x[0], x[2]) for x in sorted(sp, key=lambda y: y[2])[:6]))
for vinf in (16.62, 14.0, 12.0, 10.8, 9.0, 7.6, 5.0):
    P('  V_inf = %5.2f km/s  (K_u/K_u,v27 = %.3f, ell = %3.0f kpc): SPARC polarisable (V_inf,sp > V_inf) = %5.1f %%'
      % (vinf, (vinf / vinf_of_K(KU))**2, ELL0 * vinf / vinf_of_K(KU), 100 * np.mean(vs > vinf)))

# ---------------- satellite margins (1106/V) and the window ----------------
V0 = vinf_of_K(KU)
P('\n## Satellites in the host domain (1106/V, "une seule polarisation par milieu"): margin = factor by which the gradient')
P('   cost exceeds the gain at V_inf = 16.5 km/s ; dividing K_u by the margin brings it to 1.')
Vs_LMC, Vh = 92.0, 200.0
Vb = 4 * np.sqrt(2) * np.pi * SIGS * 16.5 / Vh
P('  analytic Poincare bound (separable gain): V_s < 4 sqrt2 pi sig* V_inf / V_h = %.0f km/s (V_inf = 16.5) ;'
  ' LMC margin (V_b/V_s)^2 = %.1f -> V_inf >= %.1f km/s' % (Vb, (Vb / Vs_LMC)**2, 16.5 * Vs_LMC / Vb))
for lab, m in (('8 dSph, joint vectorial cost, domain r_J', (135, 450)), ('LMC, joint vectorial cost, domain r_J', (4.8, 5.4)),
               ('LMC, joint vectorial cost, domain 2 r_J', (1.4, 1.6)), ('LMC, separable cost, domain r_J', (60, 150))):
    P('  %-42s margin %5.1f-%5.1f -> K_u >= %.3f-%.3f K_u,v27 ; V_inf >= %.1f-%.1f km/s ; ell >= %.0f-%.0f kpc'
      % (lab, m[0], m[1], 1 / m[1], 1 / m[0], 16.5 / np.sqrt(m[1]), 16.5 / np.sqrt(m[0]),
         ELL0 / np.sqrt(m[1]), ELL0 / np.sqrt(m[0])))
vA, vC = D['Aquarius']['vsp'], D['CVnIdwA']['vsp']
P('\n## Window (isolated dwarfs all polarisable, as the data prefer, AND LMC dust in the host):')
P('  upper bound: V_inf < V_inf,sp(Aquarius) = %.2f km/s -> K_u < %.3f K_u,v27, ell < %.0f kpc (CVnIdwA: %.2f)'
  % (vA, (vA / V0)**2, ELL0 * vA / V0, vC))
for m in (5.4, 4.8, 1.6, 1.4):
    vmin = V0 / np.sqrt(m)
    P('  LMC margin %.1f: V_inf >= %.2f km/s -> window %s' % (m, vmin, ('[%.2f, %.2f] km/s, K_u in [%.3f, %.3f] K_u,v27, ell in [%.0f, %.0f] kpc'
      % (vmin, vA, 1 / m, (vA / V0)**2, ELL0 / np.sqrt(m), ELL0 * vA / V0)) if vmin < vA else 'CLOSED'))

open('/home/claude/gkr/dossier_1237/V/v2_criteria_out.txt', 'w').write('\n'.join(out) + '\n')
