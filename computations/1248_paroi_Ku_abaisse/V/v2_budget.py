"""1248 / V - Q2: track C of 1240 at k = 0.125 / 0.3 / 0.42 (families from v2_family_*_out.txt, 1240 families at 0.12 / 0.2
for reference). Same budget as 1240/V/v3_budget.py (birth activity of an NFW of M200 at z = 0, field cost ignored: generous),
plus: the k at which each requirement is met with birth activity only, the existence threshold in M200, the Read dwarfs,
Leo I/II, Leo T and Phoenix (host activity lam_h at 211-262 and 409-415 kpc), and the overlap with the 1247 window.
Run: python3 -I -B v2_budget.py
"""
import sys, re, glob
for p in ('/home/claude/gkr/dossier_1240/V', '/home/claude/gkr/dossier_1229/V', '/home/claude/gkr/dossier_1231/V',
          '/home/claude/gkr/dossier_1230/V', '/home/claude/gkr/dossier_1239/V'):
    sys.path.insert(0, p)
import numpy as np
from scipy.optimize import brentq
from lib1240 import PI0, KU, SIGS, ell_of_K
from lib1229 import NFW, Pi0, FB

OUT = '/home/claude/gkr/dossier_1248/V/v2_budget_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

ELL1 = ell_of_K(KU)
def Qmin(k): return 8.22 * (ELL1 * np.sqrt(k))**3


def Qbirth(M, z=0.0):
    H = NFW(M, z)
    rn = brentq(lambda r: (1 - FB) * H.rho(r) - Pi0(z) / SIGS**2, 1e-3 * H.R200, 50 * H.R200)
    return 4 * np.pi / 3 * rn**3, H.V200


def parse(fn):
    txt = open(fn).read()
    N = float(re.search(r'N = ([0-9.e+]+) Msun', txt).group(1))
    k = float(re.search(r'k = ([0-9.]+) ;', txt).group(1))
    rows = []
    for ln in txt.splitlines():
        m = re.match(r'\s+(0\.\d{3})\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([0-9.e+]+)\s+([0-9.]+)\s+([0-9.]+)\s+([-+0-9.]+)\s+([0-9.]+)\s+(.*)$', ln)
        if m:
            lh = [float(x) for x in m.group(11).split()]
            rows.append([float(m.group(1)), float(m.group(2)), float(m.group(6)), float(m.group(7)), float(m.group(10))] + lh)
    res = dict(N=N, k=k, rows=rows, txt=txt)
    m = re.search(r'CRITERION law\+ceiling: mu\* = ([0-9.]+) -> R_h = ([0-9]+) kpc, Q = ([0-9.e+]+)', txt)
    res['law'] = (float(m.group(1)), float(m.group(2)), float(m.group(3))) if m else None
    res['extra'] = {}
    for mm in re.finditer(r'\+ lam_h >= ([0-9.]+) at (both|Leo T 409 / Phoenix 415)\s*: mu\* = ([0-9.na]+) -> R_h = ([0-9na]+) kpc, Q = ([0-9.e+na]+)', txt):
        res['extra'][(float(mm.group(1)), mm.group(2))] = (float(mm.group(3)), float(mm.group(4)), float(mm.group(5)))
    return res

files = sorted(glob.glob('/home/claude/gkr/dossier_1248/V/v2_family_*_out.txt')) + \
        sorted(glob.glob('/home/claude/gkr/dossier_1240/V/v1b_family_*_out.txt'))
R = {}
for fn in files:
    tag = fn.split('family_')[1].replace('_out.txt', '')
    try:
        R[tag] = parse(fn)
    except Exception as e:
        P('  %s: not parsed (%s)' % (tag, e))

# ---------------- Milky Way ----------------
P('# A. Milky Way (M_b 6e10, law charge to r_ex = 180 kpc, N = 1.21e12) ; birth activity of M200 = 1.2e12: Q_b = %.3e kpc^3' % Qbirth(1.2e12)[0])
Qb_mw, V200 = Qbirth(1.2e12)
P('  k      Q_min     Q_b/Q_min | law+ceiling: mu*  R_h  Q_need  Q_need/Q_b | +Leo I/II lam_h>=0.95: R_h  Q  ratio | +lam_h>=0.95 at 409-415 (Leo T, Phoenix): R_h Q ratio')
mwk = []
for tag in sorted([t for t in R if t.startswith('mw')], key=lambda t: R[t]['k']):
    r = R[tag]; k = r['k']
    law = r['law']
    leo = r['extra'].get((0.95, 'both'), (np.nan, np.nan, np.nan))
    far = r['extra'].get((0.95, 'Leo T 409 / Phoenix 415'), (np.nan, np.nan, np.nan))
    P('  %.3f  %.2e  %6.2f    | %.3f  %4.0f  %.2e  %5.2f     | %4.0f  %.2e  %5.2f | %4.0f  %.2e  %5.2f   [%s]'
      % (k, Qmin(k), Qb_mw / Qmin(k), law[0], law[1], law[2], law[2] / Qb_mw, leo[1], leo[2], leo[2] / Qb_mw,
         far[1], far[2], far[2] / Qb_mw, tag))
    mwk.append((k, law[2], leo[2], far[2]))
mwk = np.array(mwk)
# k at which birth activity alone meets the requirement (log-log interpolation in k)
for j, lab in ((1, 'law intact + ceiling'), (2, '+ Leo I/II (lam_h >= 0.95)'), (3, '+ lam_h >= 0.95 at 409-415 kpc')):
    ok = np.isfinite(mwk[:, j])
    x, y = np.log(mwk[ok, 0]), np.log(mwk[ok, j] / Qb_mw)
    kstar = np.exp(np.interp(0.0, y, x)) if (y.min() < 0 < y.max()) else np.nan
    P('  birth activity alone meets "%s" for k <= %.3f (Q_need/Q_b = %s at k = %s)'
      % (lab, kstar, ' '.join('%.2f' % np.exp(v) for v in y), ' '.join('%.3f' % np.exp(v) for v in x)))
# accretion-heat efficiency (1239 bound), as in 1240
for tag in [t for t in R if t.startswith('mw') and R[t]['k'] in (0.125, 0.3, 0.42)]:
    r = R[tag]
    far = r['extra'].get((0.95, 'Leo T 409 / Phoenix 415'), (np.nan,) * 3)
    for lab, Q, mu in (('law', r['law'][2], r['law'][0]), ('Leo', r['extra'].get((0.95, 'both'), (np.nan,) * 3)[2],
                                                           r['extra'].get((0.95, 'both'), (np.nan,) * 3)[0]),
                       ('Phoenix inside', far[2], far[0])):
        Qh = np.array([0.75, 0.99]) * r['N'] * (SIGS**2 + V200**2) / (mu * PI0)
        P('  k=%.3f %-4s: accretion heat needed eta = %.2f-%.2f' % (r['k'], lab, *((Q - Qb_mw) / Qh[::-1])))

# ---------------- dwarfs and intermediate masses ----------------
P('\n# B. smaller galaxies (Hernquist baryons, law charge to r_ex ; M200 ~ N as in 1240)')
P('  object             k      Q_min     M200      Q_b       Q_b/Q_min (exist)  Q_need(law)  Q_need/Q_b  Q_need/ell^3')
dw = {}
for tag in sorted([t for t in R if t.startswith('d')], key=lambda t: (t.split('_k')[0], R[t]['k'])):
    r = R[tag]; k = r['k']
    if r['law'] is None:
        P('  %-18s %.3f  (no criterion line)' % (tag, k)); continue
    M200 = r['N'] if 'r40' not in tag or tag.startswith('d1e8') else 2 * r['N']
    if tag.startswith('d1e8'):
        M200 = max(r['N'], 1e10)            # inventory of a 1e8 dwarf: use a 1e10 halo (Read-like)
    Qb = Qbirth(M200)[0]
    Q = r['law'][2]
    ell = ELL1 * np.sqrt(k)
    P('  %-18s %.3f  %.2e  %.2e  %.2e  %8.3f           %.2e     %7.1f     %6.1f'
      % (tag.split('_k')[0], k, Qmin(k), M200, Qb, Qb / Qmin(k), Q, Q / Qb, Q / ell**3))
    dw.setdefault(tag.split('_k')[0], []).append((k, Q / ell**3))

for tag in [t for t in R if t.startswith('d3e10') or t.startswith('d1e11')]:
    r = R[tag]
    if r['law'] is None or r['k'] < 0.25:
        continue
    Qb2, V2 = Qbirth(r['N'])
    Qh = np.array([0.75, 0.99]) * r['N'] * (SIGS**2 + V2**2) / (r['law'][0] * PI0)
    P('  %-12s k=%.3f: accretion heat needed eta = %.2f-%.2f (Q_need/Q_b = %.2f)' % (tag.split('_k')[0], r['k'], *((r['law'][2] - Qb2) / Qh[::-1]), r['law'][2] / Qb2))

# ---------------- Read irregulars ----------------
P('\n# C. Read et al. (2019) isolated irregulars (M200 from Read+2019, as in 1237/1240): existence and law factors')
cq = [v for t, v in dw.items() if t.startswith('d1e8') or t.startswith('d1e9_r80')]
cq = np.array([x for v in cq for x in v])
P('  Q_need/ell^3 for small dwarfs (families d1e8_r40, d1e9_r80): %s' % ', '.join('k=%.3f: %.0f' % (a, b) for a, b in cq))
qmin_c, qmax_c = cq[:, 1].min(), cq[:, 1].max()
read = [('Aquarius', 0.68e9), ('CVnIdwA', 1.7e9), ('WLM', 8.3e9), ('DDO 87', 11.3e9), ('DDO 52', 12.0e9), ('DDO 154', 12.6e9),
        ('DDO 168', 21.0e9), ('NGC 2366', 24.0e9)]
P('  name       M200      Q_b       ' + '   '.join('k=%.3f: exist x / law x' % k for k in (0.125, 0.3, 0.42)))
for nm, M in read:
    Qb = Qbirth(M)[0]
    cells = []
    for k in (0.125, 0.3, 0.42):
        ell = ELL1 * np.sqrt(k)
        cells.append('%7.0f / %5.0f-%5.0f' % (Qmin(k) / Qb, qmin_c * ell**3 / Qb, qmax_c * ell**3 / Qb))
    P('  %-9s  %.2e  %.2e  ' % (nm, M, Qb) + '   '.join(cells))
for M in (1e10,):
    Qb = Qbirth(M)[0]
    P('  halo 1e10 : Q_b = %.2e ; existence factor Q_min/Q_b = %s ; law factor = %s'
      % (Qb, ', '.join('k=%.3f: %.0f' % (k, Qmin(k) / Qb) for k in (0.12, 0.125, 0.2, 0.3, 0.42)),
         ', '.join('k=%.3f: %.0f-%.0f' % (k, qmin_c * (ELL1 * np.sqrt(k))**3 / Qb, qmax_c * (ELL1 * np.sqrt(k))**3 / Qb)
                   for k in (0.125, 0.3, 0.42))))

# ---------------- existence threshold in mass and the k needed by each dwarf ----------------
P('\n# D. existence threshold: M200 such that Q_b(M200) = Q_min(k) ; and k_max for existence of a given halo (Q_min(k) = Q_b)')
for k in (0.12, 0.125, 0.2, 0.3, 0.42, 1.0):
    Mth = np.exp(brentq(lambda lm: np.log(Qbirth(np.exp(lm))[0] / Qmin(k)), np.log(1e9), np.log(1e14)))
    P('  k = %.3f : existence threshold M200 = %.2e Msun' % (k, Mth))
for nm, M in read + [('halo 1e10', 1e10), ('halo 1e11', 1e11)]:
    Qb = Qbirth(M)[0]
    kex = (Qb / Qmin(1.0))**(2 / 3)
    klaw = ((Qb / qmax_c) / ELL1**3)**(2 / 3), ((Qb / qmin_c) / ELL1**3)**(2 / 3)
    P('  %-9s M200 %.2e: exists for k <= %.4f ; law intact for k <= %.4f-%.4f' % (nm, M, kex, *klaw))

P('\n# E. overlap with the 1247 window k in [0.125, 0.42] ([0.33, 0.42] with the heavy M33 halo)')
P('  see sections A and D: the MW needs k below the value printed in A; the dwarfs need k below the values in D.')
open(OUT, 'w').write('\n'.join(out) + '\n')
