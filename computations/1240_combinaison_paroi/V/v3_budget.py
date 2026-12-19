"""1240 / V - Q3 (b, c): activity budget at k = 0.2 and 0.12 (needs from v1b_family_*_out.txt).

For each object: need Q_need (law intact lam(r_c) >= 0.99 and mu - latent <= 0.96 ; for the MW also lam_h at Leo I/II),
birth activity Q_b (NFW of M200 ~ N, z = 0, field cost ignored: generous), existence ratio Q_b/Q_min,
accretion-heat bound (1239): Q_heat <= M_acc e / mu*, M_acc = 0.75-0.99 N (v27), e = sig*^2 + V200^2 (step + fall, generous),
efficiency needed eta = (Q_need - Q_b)/Q_heat  (meaningful only if Q_b >= Q_min: otherwise no seed survives).
Mergers: activity per unit mass carried by progenitors, Q_b(M,z)/M, versus the z = 0 birth value.
Run: python3 -I v3_budget.py
"""
import sys, re, glob
for p in ('/home/claude/gkr/dossier_1240/V', '/home/claude/gkr/dossier_1229/V', '/home/claude/gkr/dossier_1231/V',
          '/home/claude/gkr/dossier_1230/V', '/home/claude/gkr/dossier_1239/V'):
    sys.path.insert(0, p)
import numpy as np
from scipy.optimize import brentq
from lib1240 import PI0, KU, SIGS, ell_of_K
from lib1229 import NFW, Pi0, FB, Ez

out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)


def Qbirth(M, z=0.0):
    H = NFW(M, z)
    rn = brentq(lambda r: (1 - FB) * H.rho(r) - Pi0(z) / SIGS**2, 1e-3 * H.R200, 50 * H.R200)
    return 4 * np.pi / 3 * rn**3, H.V200


def parse(fn):
    txt = open(fn).read()
    N = float(re.search(r'N = ([0-9.e+]+) Msun', txt).group(1))
    k = float(re.search(r'k = ([0-9.]+) ;', txt).group(1))
    m = re.search(r'CRITERION law\+ceiling: mu\* = ([0-9.]+) -> R_h = ([0-9]+) kpc, Q = ([0-9.e+]+)', txt)
    res = dict(N=N, k=k, mu=float(m.group(1)), Rh=float(m.group(2)), Q=float(m.group(3)), extra=[])
    for mm in re.finditer(r'\+ lam_h >= ([0-9.]+) at both\s+: mu\* = ([0-9.]+) -> R_h = ([0-9]+) kpc, Q = ([0-9.e+]+)', txt):
        res['extra'].append((float(mm.group(1)), float(mm.group(2)), float(mm.group(3)), float(mm.group(4))))
    return res


P('# object                     k     N        M200~     R_h   Q_need     mu*   Q_b       Q_b/Q_min  Q_need/Q_b  Q_heat(75-99%%)      eta needed')
files = sorted(glob.glob('/home/claude/gkr/dossier_1240/V/v1b_family_*_out.txt'))
for fn in files:
    tag = fn.split('v1b_family_')[1].replace('_out.txt', '')
    try:
        r = parse(fn)
    except Exception as e:
        P('  %s: not parsed (%s)' % (tag, e)); continue
    M200 = r['N'] if 'r40' not in tag else r['N'] * 2.0      # r_ex = 40: same halo as r_ex = 80 (inventory cut)
    if tag.startswith('mw'):
        M200 = 1.2e12
    Qb, V200 = Qbirth(M200)
    Qmin = 8.22 * ell_of_K(r['k'] * KU)**3
    cases = [('law+ceiling', r['mu'], r['Rh'], r['Q'])] + [('+Leo lam_h>=%.2f' % t, mu, Rh, Q) for (t, mu, Rh, Q) in r['extra']]
    for lab, mu, Rh, Q in cases:
        e = SIGS**2 + V200**2
        Qh = np.array([0.75, 0.99]) * r['N'] * e / (mu * PI0)
        eta = (Q - Qb) / Qh
        P('  %-17s %-17s %.2f %.2e %.2e %4.0f  %.2e  %.3f  %.2e  %7.3f   %7.2f    %.2e-%.2e  %s'
          % (tag, lab, r['k'], r['N'], M200, Rh, Q, mu, Qb, Qb / Qmin, Q / Qb, Qh[0], Qh[1],
             ('%.2f-%.2f' % (eta[1], eta[0])) + ('' if Qb >= Qmin else '  [no seed: Q_b < Q_min]')))

P('\n# mergers: activity per unit mass carried by progenitors (birth at z, NFW c(M,z)), relative to M200 = 1e12 at z = 0')
q0 = Qbirth(1e12, 0.0)[0] / 1e12
for z in (0.0, 0.5, 1.0, 2.0, 3.0, 5.0):
    for M in (1e10, 1e11, 5e11):
        try:
            qz = Qbirth(M, z)[0] / M
            P('  z=%.1f M=%.0e : Q_b/M = %.2e kpc^3/Msun = %.3f x (Q_b/M of 1e12 at z=0)' % (z, M, qz, qz / q0))
        except ValueError:
            pass
open('/home/claude/gkr/dossier_1240/V/v3_budget_out.txt', 'w').write('\n'.join(out) + '\n')
