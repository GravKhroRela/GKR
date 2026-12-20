"""1264 - V. v2 : moment herite realiste.
Profils de moment de la charge compacte D, a moment total fixe J = jbar(lambda') M_c :
  R  : rotation rigide (reference 1262) ;
  Bk : profil universel de Bullock et al. 2001, M(<j)/M = mu j/(j0+j), porte par des cylindres
       (rotation constante sur les cylindres, j(varpi) tel que M_cyl(<varpi) = M(<j)) ; mu = 1,06 / 1,25 / 2 ;
  Sh : coquilles, j(M) = jbar (s+1) (M/M_c)^s, s = 1,3 (Bullock : j(M) ~ M^1,3), rotation par coquille.
Effet sur la loi : (i) l = 0 non lineaire local V'(q) = g_b - c0(r) ; (ii) prescription locale point par point
(pole / equateur) ; (iii) l = 2 lineaire : (1/r^2)(r^2 A psi2')' - 6 B psi2/r^2 = -[lap Pi]_2 , A = V'', B = V'/q,
Pi(varpi) = int j^2/varpi^3 dvarpi (potentiel centrifuge), raccord exterieur psi2 ~ r^-3 a R_c.
(iv) version auto-coherente l = 0 : la masse se redistribue, j reste attache a la masse (coquilles).
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from math import erf, log, sqrt
from lib1264 import *

Iz = Iz_profile()
Jstar = 4.7281e-19 * Iz
rho = rho_D()
rg = r_D[(r_D > 0) & (r_D <= R_EDGE)]
rhog = np.interp(rg, r_D, rho)

# grille d'evaluation
r = np.linspace(0.5, 172.5, 690) * KPC
g = gb(r)
q0 = qlaw(g)
A = vpp(q0)
B = vp(q0) / q0
Mr = np.interp(r, r_D, Mc_D)

# cylindres
wv = np.linspace(0, R_EDGE, 1400)
Mcyl, Mt = cyl_mass(rg, rhog, wv)
Mcyl = Mcyl * MC / Mt

xg, wg = leggauss(64)       # x = cos(theta)
P2 = 0.5 * (3 * xg**2 - 1)


def jfun_factory(kind, lam, mu=1.25, s=1.3):
    J = jbar(lam) * MC
    jsp = J / MC
    if kind == 'R':
        Om = J / Iz
        return lambda w: Om * w**2, 'cyl'
    if kind == 'Bk':
        f = np.clip(Mcyl / MC, 0, 1 - 1e-12)
        jw = bullock_jofm(np.minimum(f, mu * (1 - 1e-9)), mu, jsp)
        return (lambda w: np.interp(w, wv, jw)), 'cyl'
    if kind == 'Sh':
        return (lambda M: jsp * (s + 1) * (np.clip(M, 0, MC) / MC)**s), 'shell'


def centrifuge(kind, lam, mu=1.25, s=1.3, Mprof=None):
    """renvoie c0(r) (moyenne spherique de la composante radiale), c_eq(r), Pi0(r), Pi2(r)"""
    jf, typ = jfun_factory(kind, lam, mu, s)
    if typ == 'cyl':
        sin = np.sqrt(1 - xg**2)
        c0 = np.empty_like(r); ceq = np.empty_like(r); Pi0 = np.empty_like(r); Pi2 = np.empty_like(r)
        # potentiel centrifuge Pi(varpi) = int_0^varpi j^2/w^3 dw
        ww = np.linspace(1e-3 * KPC, R_EDGE, 4000)
        integrand = jf(ww)**2 / ww**3
        Piw = np.concatenate([[0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(ww))])
        for k, rk in enumerate(r):
            w = rk * sin
            cr = jf(w)**2 / np.maximum(w, 1e-30)**3 * sin          # composante radiale
            c0[k] = 0.5 * np.sum(wg * cr)
            ceq[k] = jf(np.array([rk]))[0]**2 / rk**3
            Pw = np.interp(w, ww, Piw)
            Pi0[k] = 0.5 * np.sum(wg * Pw)
            Pi2[k] = 2.5 * np.sum(wg * Pw * P2)
        return c0, ceq, Pi0, Pi2
    else:
        M = Mr if Mprof is None else Mprof
        j = jf(M)
        Om = 1.5 * j / r**2
        c0 = (2 / 3) * Om**2 * r
        # rotation par coquille : Pi non defini (pas barotrope) ; on prend Pi2 = -Om^2 r^2/3 localement
        return c0, Om**2 * r, Om**2 * r**2 / 3, -Om**2 * r**2 / 3


def l2_solve(Pi2):
    """(1/r^2)(r^2 A psi')' - 6 B psi/r^2 = -S,  S = (1/r^2)(r^2 Pi2')' - 6 Pi2/r^2 ; psi ~ r^2 en 0, psi' = -3 psi/R au bord"""
    n = len(r); h = r[1] - r[0]
    S = np.gradient(r**2 * np.gradient(Pi2, r), r) / r**2 - 6 * Pi2 / r**2
    Mx = np.zeros((n, n)); rhs = -S.copy()
    for i in range(1, n - 1):
        rp, rm = r[i] + h / 2, r[i] - h / 2
        Ap, Am = np.interp(rp, r, A), np.interp(rm, r, A)
        Mx[i, i + 1] = rp**2 * Ap / (h**2 * r[i]**2)
        Mx[i, i - 1] = rm**2 * Am / (h**2 * r[i]**2)
        Mx[i, i] = -(rp**2 * Ap + rm**2 * Am) / (h**2 * r[i]**2) - 6 * B[i] / r[i]**2
    # centre : psi(r0) = psi(r1) (r0/r1)^2
    Mx[0, 0] = 1; Mx[0, 1] = -(r[0] / r[1])**2; rhs[0] = 0
    # bord : (psi_n - psi_{n-1})/h = -3 psi_n / R
    Mx[-1, -1] = 1 / h + 3 / r[-1]; Mx[-1, -2] = -1 / h; rhs[-1] = 0
    psi = np.linalg.solve(Mx, rhs)
    return psi, np.gradient(psi, r)


def analyse(kind, lam, mu=1.25, s=1.3, verbose=True, tag=''):
    c0, ceq, Pi0, Pi2 = centrifuge(kind, lam, mu, s)
    q1 = qlaw(g - c0)
    d0 = (q1 - q0) / (g + q0)
    deq_loc = (qlaw(g - ceq) - q0) / (g + q0)          # prescription locale, equateur (pole : 0)
    psi2, dpsi2 = l2_solve(Pi2)
    # delta q_r (vers l'exterieur, positif = q reduit) = c0/A (l=0) + dpsi2 * (-1) ... : dq_r = -psi' ; q (vers l'interieur) change de -dq_r
    dq2 = -dpsi2      # amplitude l = 2 de la composante radiale de delta q (vers l'exterieur)
    deq_lin = (-(c0 / A) - dq2 * (-0.5)) / (g + q0)    # equateur P2 = -1/2
    dpol_lin = (-(c0 / A) - dq2 * 1.0) / (g + q0)      # pole P2 = 1
    unb = np.where(ceq >= g)[0]
    res = dict(d0=d0, deq_loc=deq_loc, deq_lin=deq_lin, dpol_lin=dpol_lin, c0=c0, ceq=ceq,
               unbound=(r[unb[0]] / KPC if len(unb) else None))
    if verbose:
        print(f'--- {kind}{tag} lambda\'={lam} : equateur non lie des '
              f'{res["unbound"]:.0f} kpc' if res['unbound'] else f'--- {kind}{tag} lambda\'={lam} : equateur lie jusqu\'a 172,5 kpc')
        for rk in (30, 50, 100, 150, 170):
            i = np.argmin(abs(r / KPC - rk))
            print(f'   {rk:>3} kpc : c0/g_b={c0[i]/g[i]:.3f} ; l=0 {d0[i]*100:+6.2f} % ; local eq {deq_loc[i]*100:+6.1f} % ; '
                  f'lin l0+l2 : eq {deq_lin[i]*100:+6.2f} %, pole {dpol_lin[i]*100:+6.2f} %')
    return res


print(f'J* = {Jstar:.4e} ; J_inh(0,035) = {jbar(0.035)*MC:.4e} = {jbar(0.035)*MC/Jstar:.2f} J*')
# part du moment sous 50 et 100 kpc pour chaque profil (lambda' = 0,035)
for kind, mu in (('R', None), ('Bk', 1.25), ('Bk', 1.06), ('Bk', 2.0), ('Sh', None)):
    jf, typ = jfun_factory(kind, 0.035, mu if mu else 1.25)
    if typ == 'cyl':
        dMc = np.diff(Mcyl); wm = 0.5 * (wv[1:] + wv[:-1])
        Jc = np.concatenate([[0], np.cumsum(jf(wm) * dMc)])
        lab = f'{kind}(mu={mu})' if mu else kind
        print(f'{lab:12s}: J total = {Jc[-1]/Jstar:.2f} J* ; part du moment portee par varpi < 50 / 100 kpc : '
              f'{np.interp(50*KPC, wv, Jc)/Jc[-1]*100:.1f} % / {np.interp(100*KPC, wv, Jc)/Jc[-1]*100:.1f} % ; '
              f'v_phi(eq) a 50/100/170 kpc = {jf(np.array([50*KPC]))[0]/(50*KPC)/1e3:.1f}/{jf(np.array([100*KPC]))[0]/(100*KPC)/1e3:.1f}/{jf(np.array([170*KPC]))[0]/(170*KPC)/1e3:.1f} km/s')
    else:
        dM = np.diff(Mc_D); jm = jf(0.5 * (Mc_D[1:] + Mc_D[:-1]))
        Jc = np.concatenate([[0], np.cumsum(jm * dM)])
        print(f'{"Sh(s=1,3)":12s}: J total = {Jc[-1]/Jstar:.2f} J* ; part du moment sous r = 50 / 100 kpc : '
              f'{np.interp(50*KPC, r_D, Jc)/Jc[-1]*100:.1f} % / {np.interp(100*KPC, r_D, Jc)/Jc[-1]*100:.1f} %')

print('\n=== lambda\' = 0,035 (mediane) ===')
R = {}
for kind, mu, tag in (('R', 1.25, ''), ('Bk', 1.25, '(mu=1,25)'), ('Bk', 1.06, '(mu=1,06)'), ('Bk', 2.0, '(mu=2)'), ('Sh', 1.25, '(s=1,3)')):
    R[kind + tag] = analyse(kind, 0.035, mu, tag=tag)

# controle du solveur l=2 : rotation rigide en isotrope fictif A=B -> psi2 = -Pi2/A si A const (verif. qualitative)

# seuils et distribution log-normale
print('\n=== seuils en lambde\' (max sur 5-172,5 kpc de |delta_g| l=0 ; et equateur lineaire) ===')
m5 = r >= 5 * KPC
def maxd(kind, lam, mu, key, rmax):
    res = analyse(kind, lam, mu, verbose=False)
    m = m5 & (r <= rmax * KPC)
    if res['unbound'] is not None and res['unbound'] <= rmax:
        return 9.9
    return np.max(np.abs(res[key][m]))
for kind, mu, lab in (('R', 1.25, 'R'), ('Bk', 1.25, 'Bk(1,25)'), ('Bk', 1.06, 'Bk(1,06)'), ('Bk', 2.0, 'Bk(2)'), ('Sh', 1.25, 'Sh(1,3)')):
    out = []
    for rmax in (100, 150, 172.5):
        for tol in (0.045, 0.14):
            lo, hi = 1e-4, 0.3
            for _ in range(40):
                mid = sqrt(lo * hi)
                if maxd(kind, mid, mu, 'd0', rmax) > tol:
                    hi = mid
                else:
                    lo = mid
            frac = 0.5 * (1 + erf(log(lo / 0.035) / (0.5 * sqrt(2))))
            out.append(f'r<={rmax:g}, tol {tol*100:.1f}%: lam<={lo:.4f} (P={frac:.2f})')
    print(f'{lab:9s} ' + ' | '.join(out))

# distribution des decalages a 100 et 150 kpc pour la loi log-normale (l=0)
print('\n=== quantiles de |delta_g| (l=0) sur la distribution log-normale (0,035 ; 0,5) ===')
qs = (0.16, 0.5, 0.84)
for kind, mu, lab in (('R', 1.25, 'R'), ('Bk', 1.25, 'Bk(1,25)'), ('Sh', 1.25, 'Sh(1,3)')):
    out = []
    for qq in qs:
        lam = 0.035 * np.exp(0.5 * sqrt(2) * __import__('scipy.special', fromlist=['erfinv']).erfinv(2 * qq - 1))
        res = analyse(kind, lam, mu, verbose=False)
        vals = []
        for rk in (50, 100, 150):
            i = np.argmin(abs(r / KPC - rk))
            vals.append('non lie' if (res['unbound'] and res['unbound'] <= rk) or not np.isfinite(res['d0'][i]) or res['d0'][i] <= -0.99 else f'{abs(res["d0"][i])*100:.1f}%')
        out.append(f'q{int(qq*100)} (lam={lam:.4f}): 50/100/150 kpc = ' + '/'.join(vals))
    print(f'{lab:9s} ' + ' ; '.join(out))
