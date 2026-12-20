"""1269 / V -- Q5 : rotation heritee de la charge dans le cadre minimal (charge condensee jusqu'a r_f).
Equilibre en moyenne spherique (v27 ; 1264) : V'(q) = g_b - c0, c0 = <v_phi^2 sin(theta)/R_cyl> = (2/3) v^2(r)/r
pour v_phi = v(r) sin(theta). Profil de moment : v(r) = v0 (r/R200)^(s-1) (j ~ r^s sur une coquille ;
avec M ~ r, j(M) ~ M^s ; s = 1 et 1,3). Normalisation : moment specifique moyen dans R200 = sqrt2 lambda' V200 R200
(Bullock et al. 2001), la charge ayant le moment specifique du halo herite. M200 : Moster 2013 (de memoire), M* = M_b/1,4.
Champ : g = g_b + q avec q = a0 x_law((g_b - c0)/a0) ; delta g/g relatif a la loi sans rotation.
Baryons ponctuels (r >> disque).
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1269/V')
import numpy as np
from lib1269 import *

OUT = '/home/claude/gkr/dossier_1269/V/v4_rotation_out.txt'
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

RS = np.array([30., 50., 100., 200., 300., 500., 800.])


def dgg(Mb, lam, s, r):
    M2 = M200_of_Mstar(Mb / 1.4)
    R2, V2 = r200(M2), V200(M2)
    v0 = 4 * np.sqrt(2) * (s + 1) * lam * V2 / np.pi
    v = v0 * (r / R2) ** (s - 1)
    c0 = (2 / 3) * v ** 2 / r
    gb = G * Mb / r ** 2
    g0 = g_law(gb)
    eff = gb - c0
    g1 = np.where(eff > 0, gb + A0 * x_law(np.maximum(eff, 1e-30) / A0), np.nan)
    req = v ** 2 / r                     # equateur
    return g1 / g0 - 1, c0 / gb, req / gb, v0, R2, V2


P('delta g / g (%) ; "nl" = moyenne spherique non liee (c0 > g_b)')
for Mb in (1e10, 6e10, 1e11):
    rf = r_front_deep(Vf(Mb), 3.0); rf25 = r_front_deep(Vf(Mb), 2.5)
    for s in (1.0, 1.3):
        for lam in (0.02, 0.035, 0.06):
            d, cg, eq, v0, R2, V2 = dgg(Mb, lam, s, RS)
            rr = np.logspace(0.5, 3.5, 600)
            _, cgr, eqr, *_ = dgg(Mb, lam, s, rr)
            r_eq = rr[np.argmax(eqr >= 1)] if np.any(eqr >= 1) else np.inf
            r_nl = rr[np.argmax(cgr >= 1)] if np.any(cgr >= 1) else np.inf
            P(f'  Mb={Mb:.0e} s={s} lam={lam}: v0={v0:.0f} km/s (V200={V2:.0f}, R200={R2:.0f}) | ' +
              ' '.join(f'{int(r)}:{(x*100 if np.isfinite(x) else np.nan):+.0f}' for r, x in zip(RS, d)) +
              f' | equateur non lie des {r_eq:.0f} kpc, moyenne des {r_nl:.0f} kpc ; r_f(3 eV) = {rf:.0f}, r_f(2,5) = {rf25:.0f}')

P('\nEmpilement (lentilles) : <delta g/g> sur lambda\' log-normal (mediane 0,035 ; sigma_ln = 0,5), Mb = 6e10, s = 1')
rng = np.random.default_rng(1)
lams = 0.035 * np.exp(0.5 * rng.standard_normal(4000))
for r in (100., 200., 300., 500.):
    vals = np.array([dgg(6e10, l, 1.0, np.array([r]))[0][0] for l in lams])
    fin = np.isfinite(vals)
    P(f'  r = {r:.0f} kpc : <dg/g> (lies) = {np.mean(vals[fin])*100:+.1f} % ; mediane {np.median(vals[fin])*100:+.1f} % ; '
      f'part non liee {1-fin.mean():.2f} ; part |dg/g| < 5 % : {np.mean(np.abs(np.nan_to_num(vals, nan=-1)) < 0.05):.2f}')
P('\nSeuil : lambda\' max pour |dg/g| <= 5 % jusqu\'a r, Mb = 6e10, s = 1')
for r in (100., 300., 500.):
    ls = np.logspace(-3.5, -1, 400)
    ok = [abs(dgg(6e10, l, 1.0, np.array([r]))[0][0]) <= 0.05 for l in ls]
    lmax = ls[np.where(ok)[0][-1]]
    from scipy.stats import norm
    P(f'  r = {r:.0f} kpc : lambda\' <= {lmax:.4f} ; fraction des halos : {norm.cdf(np.log(lmax/0.035)/0.5):.3f}')
open(OUT, 'w').write('\n'.join(out) + '\n')
