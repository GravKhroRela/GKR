"""1237 / V - Q4: the wall with a smaller K_u (Pi0 unchanged).

usage: python3 -I v4_wall.py PART KFRAC
  PART = empty  : track C, empty space (universal check: R_eq ~ 1.25 ell(K))
  PART = mw     : track C, Milky-Way law charge (lam = 1 to r_c = 180 kpc), family in mu
  PART = dwarf  : track C, M_b = 1e9 Msun (Hernquist a = 1 kpc), r_ex = 80 kpc (assumed, as in 1234)
  PART = balance: v27 trial wall family of 1216/1230 (lam = 1 then C^2 step), deficit F = Pi0/2 + k B + C - J_c
  KFRAC = K_u / K_u,v27
Stationary identity (1234): mu = Pi0/2 + B + [field] + latent heat on the inner tail ; 'mu - latent' estimates the need
if the charge re-equilibrated. Ceiling of track C: mu <= Pi0 - sig*^2 rhobar = 0.96 Pi0.
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1237/V')
from lib1237 import *

part, kf = sys.argv[1], float(sys.argv[2])
K = kf * KU
ell = ell_of_K(K)
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)
P('# part %s, K_u = %.3f K_u,v27 = %.3e J/m ; V_inf = %.2f km/s ; ell = %.0f kpc' % (part, kf, kf * 4e29, vinf_of_K(K), ell))


def family(mus, prof, label, **kw):
    P('--- %s ---' % label)
    P('  mu/PI0   R_h   R(0.9)  R(0.1)  R_eq   Q[kpc^3]   lam_centre lam(r_c) lam(233) lam(254)  B/PI0  latent/PI0  mu-latent')
    rows = []
    for f in mus:
        s = shoot_K(f * PI0, K, prof=prof, **kw)
        if not s['ok']:
            P('  %.3f  no stationary monotone domain found' % f); continue
        st = domain_terms(s, K, prof)
        l233 = np.interp(233.0, s['r'], s['lam']) if prof is not None else np.nan
        l254 = np.interp(254.0, s['r'], s['lam']) if prof is not None else np.nan
        P('  %.3f  %6.0f  %6.0f  %6.0f  %6.0f  %.3e  %.4f  %.4f  %.3f  %.3f  %.3f  %+.3f  %.3f'
          % (f, st['Rh'], st['r0.9'], st['r0.1'], st['Req'], st['Q'], st['lam0'], st.get('lam_rc', np.nan), l233, l254,
             st['B'] / PI0, st['lat'] / PI0, f - st['lat'] / PI0))
        rows.append((f, st['Rh'], st['Q'], st['lam0'], st.get('lam_rc', np.nan), st['B'] / PI0, st['lat'] / PI0, st['Req']))
    rows = np.array(rows)
    if len(rows) > 2:
        dQ = np.diff(rows[:, 2]) / np.diff(rows[:, 0])
        P('  dQ/dmu signs:', ' '.join('-' if x < 0 else '+' for x in dQ))
        j = np.argmin(rows[:, 2])
        P('  Q_min over the scan: %.3e kpc^3 at mu = %.3f PI0 (R_eq = %.0f kpc = %.2f ell, R_h = %.0f kpc)'
          % (rows[j, 2], rows[j, 0], rows[j, 7], rows[j, 7] / ell, rows[j, 1]))
        if prof is not None:
            ok = (rows[:, 4] >= 0.99) & (rows[:, 0] - rows[:, 6] <= 0.96)
            if ok.any():
                jj = np.where(ok)[0][-1]
                P('  smallest domain with lam(r_c) >= 0.99 AND mu - latent <= 0.96: mu = %.3f, R_h = %.0f kpc, Q = %.2e kpc^3'
                  % (rows[jj, 0], rows[jj, 1], rows[jj, 2]))
            ok2 = rows[:, 0] - rows[:, 6] <= 0.96
            if ok2.any():
                jj = np.where(ok2)[0][-1]
                P('  smallest domain with mu - latent <= 0.96 only: mu = %.3f, R_h = %.0f kpc, lam(r_c) = %.4f, Q = %.2e'
                  % (rows[jj, 0], rows[jj, 1], rows[jj, 4], rows[jj, 2]))
    return rows


if part == 'empty':
    family([0.6, 0.7, 0.8, 0.9, 0.94, 0.96, 0.97, 0.98], None, 'empty space', v_lo=-25.0, v_hi=-1e-3, nscan=12, nbis=60,
           rmax=40000.0 * np.sqrt(kf), max_step=2.0 * np.sqrt(kf))
    P('  expected from 1234 (wall units): R_eq,min = 1.25 ell = %.0f kpc, Q_min = 8.22 ell^3 = %.3e kpc^3' % (1.25 * ell, 8.22 * ell**3))
elif part == 'mw':
    prof = mw_law_profile()
    family([0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95], prof, 'Milky Way (fixed law charge)', nscan=40, nbis=55,
           max_step=min(2.0, 2.0 * np.sqrt(kf) + 0.3))
elif part == 'dwarf':
    bar = Hernquist(1e9, 1.0)
    N = 80.0**2 * q_law(bar.gb(80.0)) / G
    prof = mw_law_profile(N=N, bar=bar)
    P('dwarf: N = %.3e Msun, r_c = %.1f kpc' % (N, prof['rc']))
    family([0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95], prof, 'dwarf 1e9 (fixed law charge)', nscan=40, nbis=55,
           max_step=min(2.0, 2.0 * np.sqrt(kf) + 0.3))
elif part == 'balance':
    P('  trial family of 1216/1230: lam = 1 to r0, C^2 step of width w ; F_v27(k) = Pi0/2 + k B_v27 + C - J_c  [Pi0]')
    P('  r0    w    R_h  |  B(K_u,v27)   C     -J_c  |  F(k=1)  F(k=%.3f)' % kf)
    for r0, w in ((180, 25), (180, 100), (250, 100), (180, 300), (250, 300), (180, 600), (250, 600), (180, 780)):
        b = wall_balance(r0, w, lambda r: 0.0 * r)
        F1 = 0.5 + (b['B'] + b['C'] - b['Jc']) / PI0
        Fk = 0.5 + (kf * b['B'] + b['C'] - b['Jc']) / PI0
        P('  %4d %4d %5.0f |  %7.2f  %6.3f  %6.3f |  %6.2f  %6.2f' % (r0, w, b['Rh'], b['B'] / PI0, b['C'] / PI0, -b['Jc'] / PI0, F1, Fk))

open('/home/claude/gkr/dossier_1237/V/v4_wall_%s_%s_out.txt' % (part, ('%.3f' % kf).replace('.', 'p')), 'w').write('\n'.join(out) + '\n')
