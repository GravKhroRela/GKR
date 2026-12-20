"""1248 / V (copy of 1240/V/v1b_family.py: output path in 1248/V, Leo T / Phoenix distances added) - track-C stationary families (1234/1237 shooting, K_u as parameter) for a given object.

usage: python3 -I -B v2_family.py TAG K MB REX MU1,MU2,...
  TAG : label of the output file (v2_family_TAG_out.txt, in 1248/V)
  K   : k = K_u/K_u,v27
  MB  : baryonic mass (Msun), Hernquist ; 'mw' = MW model of 1215-1237 (Hernquist 6e10, N = 1.21e12, r_c = 180 kpc)
  REX : exhaustion radius of the law charge (kpc) when MB is a number (N = r^2 q_law(g_b)/G at r = REX)
Criteria (as in 1234/1237): law intact lam(r_c) >= 0.99 and mu - latent <= 0.96 (ceiling of the far fond),
plus, for the MW, the host activity lam_h at the distances of Leo II (211.5, 235.6) and Leo I (258.2, 262.0).
The threshold mu* is found by linear interpolation in mu; R_h and Q are interpolated in log.
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1240/V')
from lib1240 import *
from lib1230 import MW

tag, kf, mb, rex = sys.argv[1], float(sys.argv[2]), sys.argv[3], float(sys.argv[4])
mus = [float(x) for x in sys.argv[5].split(',')]
K = kf * KU
ell = ell_of_K(K)
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

if mb == 'mw':
    prof = mw_law_profile(); bar = MW; label = 'Milky Way (M_b 6e10, N 1.21e12)'
else:
    Mb = float(mb)
    a = 1.0 * (Mb / 1e9)**0.4                      # Hernquist scale (assumed size-mass scaling, 1 kpc at 1e9)
    bar = Hernquist(Mb, a)
    N = rex**2 * q_law(bar.gb(rex)) / G
    prof = mw_law_profile(N=N, bar=bar)
    label = 'M_b = %.1e (a = %.2f kpc), r_ex = %.0f kpc, N = %.3e' % (Mb, a, rex, N)
Ntot = np.interp(prof['rc'], prof['r'], prof['M'])
P('# %s ; k = %.3f ; V_inf = %.2f km/s ; ell = %.1f kpc ; r_c = %.1f kpc ; N = %.3e Msun' % (label, kf, vinf_of_K(K), ell, prof['rc'], Ntot))
DL = (211.5, 235.6, 258.2, 262.0, 409.0, 415.0)   # Leo II, Leo I (1240) ; Leo T 409 (Vaz+2023), Phoenix ~415
P('  mu/PI0   R_h   R(0.9)  R(0.1)  R_eq     Q[kpc^3]  lam(r_c)  B/PI0  latent/PI0  mu-latent  lam_h(211.5,235.6,258.2,262.0,409,415)')
rows = []
for f in mus:
    s = shoot_K(f * PI0, K, prof=prof, nscan=40, nbis=55, max_step=min(2.0, 2.0 * np.sqrt(kf) + 0.3))
    if not s['ok']:
        P('  %.3f  no stationary monotone domain found' % f); continue
    st = domain_terms(s, K, prof)
    lh = [np.interp(d, s['r'], s['lam']) for d in DL]
    P('  %.3f  %6.0f  %6.0f  %6.0f  %6.0f  %.3e  %.4f  %.3f  %+.3f  %.3f   %s'
      % (f, st['Rh'], st['r0.9'], st['r0.1'], st['Req'], st['Q'], st['lam_rc'], st['B'] / PI0, st['lat'] / PI0,
         f - st['lat'] / PI0, ' '.join('%.3f' % x for x in lh)))
    rows.append([f, st['Rh'], st['Q'], st['lam_rc'], f - st['lat'] / PI0] + lh)
rows = np.array(rows)


def threshold(col, thr, sense):
    """largest mu for which rows[:,col] stays on the good side of thr (good: >= thr if sense > 0, <= thr if < 0)"""
    x, y = rows[:, 0], rows[:, col]
    good = (y >= thr) if sense > 0 else (y <= thr)
    if good.all():
        return x[-1], False
    if not good.any():
        return np.nan, False
    j = np.argmax(~good)                           # first bad
    if j == 0:
        return np.nan, False
    x0, x1, y0, y1 = x[j - 1], x[j], y[j - 1], y[j]
    return x0 + (thr - y0) * (x1 - x0) / (y1 - y0), True


def at(mu):
    x = rows[:, 0]
    return np.exp(np.interp(mu, x, np.log(rows[:, 1]))), np.exp(np.interp(mu, x, np.log(rows[:, 2])))


if len(rows) > 2:
    P('  dQ/dmu signs: ' + ' '.join('-' if d < 0 else '+' for d in np.diff(rows[:, 2])))
    m1, _ = threshold(3, 0.99, +1)
    m2, _ = threshold(4, 0.96, -1)
    crit = [('law intact lam(r_c)>=0.99', m1), ('ceiling mu-latent<=0.96', m2)]
    base = np.nanmin([m1, m2])
    Rh, Q = at(base)
    P('  CRITERION law+ceiling: mu* = %.3f -> R_h = %.0f kpc, Q = %.3e kpc^3 = %.2f ell^3 ; (law: %.3f ; ceiling: %.3f)'
      % (base, Rh, Q, Q / ell**3, m1, m2))
    if mb == 'mw':
        for thr in (0.90, 0.95, 0.99):
            mm = [threshold(5 + i, thr, +1)[0] for i in range(6)]
            for name, sel in (('Leo II (211.5-235.6)', mm[:2]), ('Leo I (258.2-262.0)', mm[2:4]), ('both', mm[:4]), ('Leo T 409 / Phoenix 415', mm[4:])):
                mu_l = np.nanmin(list(sel) + [base])
                Rh, Q = at(mu_l)
                P('  + lam_h >= %.2f at %-20s: mu* = %.3f -> R_h = %.0f kpc, Q = %.3e kpc^3' % (thr, name, mu_l, Rh, Q))
open('/home/claude/gkr/dossier_1248/V/v2_family_%s_out.txt' % tag, 'w').write('\n'.join(out) + '\n')
