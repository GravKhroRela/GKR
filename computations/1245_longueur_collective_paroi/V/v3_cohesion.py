"""Q3 - does the cohesion (the only gradient of the charge in the action) transmit into a stiffness of lam,
K_u = c kappa eps_L (or c' kappa u_sat), with a DERIVED c ? Required c ~ 7.4.

Full quadratic form per Fourier mode for w = (dlam, sigma, v1, v2):
  x = (lam0 + dlam)(q0 z + sigma k^) + v1 e1 + v2 e2   (sigma: longitudinal change of the charge field, i.e. the charge
  moves ; v: transverse vacuum polarization), energy x 4piG:
  U_lam(|x|) - |q|^2/2 (self-gravity) + (kappa/2) lam |grad x|^2 - sigma*^2 dlam drho x 4piG,  4piG drho = -i k sigma.
Energy per volume = (1/4) w^H Q w.
"""
import sys
import numpy as np

sys.path.insert(0, '/home/claude/gkr/dossier_1245/V')
import lib1245 as L

out = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    out.append(s)


Kur = L.KU / L.K_UNIT
KAP = L.KAPPA_KPC2
EPSL_r = 36.0                     # eps_Lambda = B^2/4piG = 36 a0^2/4piG
USAT_r = 8.0 / 3.0                # u_sat = 8 a0^2/(3 C), read with C = 4 pi G  -> (2/27) eps_L

P('=' * 78)
P('v3_cohesion : Q3')
P('=' * 78)

# ---------------------------------------------------------------- A. what is required
P('\nA. Required coefficient')
for K in (L.KU, L.KU_165):
    Kr = K / L.K_UNIT
    P(f'  K_u={K:.3g}: K_u/(kappa eps_L) = {Kr/(KAP*EPSL_r):.4f}   K_u/(kappa u_sat) = {Kr/(KAP*USAT_r):.3f}'
      f'   L = sqrt(K_u/eps_L) = {np.sqrt(K/L.EPS_L)/L.KPC:.4f} kpc = {np.sqrt(K/L.EPS_L)/L.KPC/np.sqrt(KAP):.3f} sqrt(kappa)')
P(f'  3 pi^2/4 = {3*np.pi**2/4:.4f} ; (27/2)(3pi^2/4) = 81 pi^2/8 = {81*np.pi**2/8:.3f} ; u_sat/eps_L = {USAT_r/EPSL_r:.5f} = 2/27')

# ---------------------------------------------------------------- B. direct cohesion stiffness (fixed charge, k // q)
P('\nB. Direct term (fixed charge, planar/radial wall): cohesion on lam P_c, |grad(lam P_c)|^2 > P_c^2 |grad lam|^2')
P('   K_u,eff = pi^2 kappa lam^2 (1-lam) q^2 / 4piG = c kappa eps_L,  c = (pi^2/36) lam^2 (1-lam) (q/a0)^2')


def c_dir(lam, q):
    return np.pi**2 / 36 * lam**2 * (1 - lam) * q**2


for name, q, lam in (('MW wall (r_ex)', 0.046, 0.5), ('dwarf', 0.13, 0.5), ('max at q=0.046', 0.046, 2 / 3),
                     ('saturation q=a0', 1.0, 2 / 3), ('background', 0.0, 0.5), ('pole lam->0', 0.5, 1e-3)):
    c = c_dir(lam, q)
    P(f'   {name:18s} q={q:5.3f} lam={lam:5.3f}: c = {c:.3e}  c\' (u_sat) = {c*EPSL_r/USAT_r:.3e}  K/K_u = {c*KAP*EPSL_r/Kur:.2e}')
P(f'   max over lam: (pi^2/243)(q/a0)^2 = {np.pi**2/243:.4f} (q/a0)^2  ; required 7.4 -> missing x{7.4/(np.pi**2/243):.0f} even at q = a0')


# ---------------------------------------------------------------- C. full kernel
def Qmatrix(lam, q, k, theta, kappa=KAP, sstar=L.S_STAR, with_charge=True, with_vac=True, Ku=0.0):
    z = np.array([0, 0, 1.0])
    kh = np.array([np.sin(theta), 0, np.cos(theta)])
    e1 = np.array([np.cos(theta), 0, -np.sin(theta)])
    e2 = np.array([0, 1.0, 0])
    mpar, mperp = L.m_par(lam, q), L.m_perp(lam, q)
    M = mpar * np.outer(z, z) + mperp * (np.eye(3) - np.outer(z, z))
    t = kappa * lam * k**2
    U1pp = L.U1pp(q)
    g = L.Ulam_p(lam * q, lam)                    # |U_x| at x0 = lam q z
    e_ll = q**2 * (U1pp + 1) / lam
    e_lx = -q * (U1pp + 1) / lam * z
    # linear pieces of dx per variable
    D = {'l': q * z, 's': lam * kh, '1': e1, '2': e2}
    names = ['l', 's', '1', '2']
    Q = np.zeros((4, 4), dtype=complex)
    for i, a in enumerate(names):
        for j, b in enumerate(names):
            val = D[a] @ M @ D[b] + t * (D[a] @ D[b])
            if a == 'l' and b == 'l':
                val += e_ll + 2 * e_lx @ D['l']
            elif a == 'l' or b == 'l':
                other = b if a == 'l' else a
                val += e_lx @ D[other]
                if other == 's':
                    val += g * (z @ kh)             # second-order piece dlam*dq inside x, times U_x
            Q[i, j] = val
    Q[1, 1] += -1.0                               # self-gravity  -|q|^2/2
    Q[0, 1] += 1j * sstar * k                     # latent heat: -sigma*^2 dlam drho, 4piG drho = -i k sigma
    Q[1, 0] += -1j * sstar * k
    if Ku:
        Q[0, 0] += 2 * Ku / (2 * np.pi**2 * lam * (1 - lam)) * k**2
    keep = [0] + ([1] if with_charge else []) + ([2, 3] if with_vac else [])
    return Q[np.ix_(keep, keep)]


def schur(Q):
    if Q.shape[0] == 1:
        return Q[0, 0].real, True
    R = Q[1:, 1:]
    ev = np.linalg.eigvalsh(R)
    S = Q[0, 0] - Q[0, 1:] @ np.linalg.solve(R, Q[1:, 0])
    return S.real, bool(ev.min() > 0)


P('\nC. Full kernel (dlam; charge sigma; vacuum v1, v2), x 4piG, energy/vol = K(k)|dlam|^2/4')
P('   lam  q      theta  k     | fixed charge, v=0 | fixed charge + vac | free charge + vac (stable?)')
for lam, q in ((1 - 1e-9, 0.046), (0.9, 0.046), (0.5, 0.3), (0.9, 0.3)):
    for th in (0.0, np.pi / 2):
        for k in (0.01, 0.3, 3.0):
            a = schur(Qmatrix(lam, q, k, th, with_charge=False, with_vac=False))[0]
            b = schur(Qmatrix(lam, q, k, th, with_charge=False))[0]
            c, st = schur(Qmatrix(lam, q, k, th))
            P(f'   {lam:4.2f} {q:5.3f} {th:5.2f} {k:5.2f} | {a: .4e}       | {b: .4e}        | {c: .4e} ({st})')


def k2coef(lam, q, th, **kw):
    """coefficient of k^2 in K(k) (small-k fit), and the k->0 value"""
    ks = np.array([1e-4, 2e-4, 4e-4])
    res = [schur(Qmatrix(lam, q, k, th, **kw)) for k in ks]
    vals = np.array([r[0] for r in res])
    A = np.vstack([np.ones_like(ks), ks**2]).T
    c0, c2 = np.linalg.lstsq(A, vals, rcond=None)[0]
    k2coef.stable = all(r[1] for r in res)
    return c0, c2


P('\n   Gradient coefficient K_grad = (1/2) d K/d(k^2) at k -> 0, in units of K_u/(2 pi^2 lam(1-lam)) [= K_lam of the v27]')
for lam, q in ((0.95, 0.046), (0.9, 0.046), (0.9, 0.1), (0.5, 0.3), (0.75, 0.6)):
    Klam = Kur / (2 * np.pi**2 * lam * (1 - lam))
    row = []
    for th in (0.0, np.pi / 2):
        _, c2f = k2coef(lam, q, th, with_charge=False)
        _, c2c = k2coef(lam, q, th)
        tag = '' if k2coef.stable else ' (charge mode Jeans-unstable: meaningless)'
        row.append(f'th={th:4.2f}: fixed {0.5*c2f/Klam: .3e}  free {0.5*c2c/Klam: .3e}{tag}')
    P(f'   lam={lam:4.2f} q={q:5.3f}: ' + ' | '.join(row))
P('   fixed charge: positive (cohesion on lam P_c, + vacuum slaving), ~1e-5..1e-3 of K_lam ;')
P('   free charge: negative and ~1e2 K_lam (latent heat moves the charge: 1243 d2), when the charge mode is stable.')

# ---------------------------------------------------------------- D. is kappa transmitted in the charge channel ?
P('\nD. Dependence on kappa of the charge-channel gradient term (lam = 0.95, q = 0.046, theta = 0)')
for kap in (0.01, 0.1, 1.0, 10.0):
    _, c2 = k2coef(0.95, 0.046, 0.0, kappa=kap)
    _, c2f = k2coef(0.95, 0.046, 0.0, kappa=kap, with_charge=False)
    Qs = 0.95 * L.U1pp(0.046) + 0.95 * 0.05 - 1
    P(f'   kappa={kap:6.2f}: K_grad(free) = {0.5*c2: .5e}   K_grad(fixed) = {0.5*c2f: .5e}   -s*^2/(2Q_ss) = {-L.S_STAR**2/(2*Qs): .5e}')
P('   => the leading charge-channel stiffness, -sigma*^4/(8 pi G Q_ss), does not contain kappa: the cohesion is NOT')
P('      transmitted ; it only sets where the negative kernel saturates (k ~ 1/l_c), to the LOCAL value -s*^2/(2 kappa lam^3).')

# ---------------------------------------------------------------- E. global maximum of any positive cohesive stiffness
P('\nE. Maximum, over lam, q <= a0, theta, of the positive fixed-charge gradient coefficient, as c kappa eps_L (u-language)')
best = (0, None)
for lam in np.linspace(0.05, 0.95, 19):
    for q in np.linspace(0.02, 0.98, 25):
        for th in (0.0, np.pi / 4, np.pi / 2):
            _, c2 = k2coef(lam, q, th, with_charge=False)
            Kl = 0.5 * c2                                   # K_lam (coefficient of |grad lam|^2), reduced
            Ku_eff = 2 * np.pi**2 * lam * (1 - lam) * Kl    # K_u language
            c = Ku_eff / (KAP * EPSL_r)
            if c > best[0]:
                best = (c, (lam, q, th))
P(f'   max c = {best[0]:.4f} at lam={best[1][0]:.2f}, q={best[1][1]:.2f} a0, theta={best[1][2]:.2f}  (required ~7.4 ; x{7.4/best[0]:.0f} short)')
P('   and only near q ~ a0, i.e. cluster cores ; at the Milky Way wall c ~ 1e-4 ; on the background (q = 0) c = 0 ; at the pole c -> 0.')

# ---------------------------------------------------------------- F. where could eps_Lambda enter ?
P('\nF. eps_L in the action: L_I contains -eps_L, independent of lam (d eps_L/d lam = 0): no channel to a lam-gradient.')
P('   The natural unit of any cohesive stiffness is kappa q^2/4piG <= kappa a0^2/4piG = kappa eps_L/36 (q <= a0).')
P(f'   To reach 7.4 kappa eps_L one would need an effective field q_eff = sqrt(36*7.4/(pi^2/36*4/27))... = '
  f'{np.sqrt(7.4/(np.pi**2/243)):.1f} a0 > a0 : outside the domain of the potential.')

# ---------------------------------------------------------------- G. look-elsewhere : L = 0.873 kpc vs l_c(q)
P('\nG. Look-elsewhere check: L = sqrt(K_u/eps_L) = 0.873 kpc against the healing length l_c(q) = sqrt(kappa/V\'\'(q))')
from scipy.optimize import brentq
Lreq = np.sqrt(L.KU / L.EPS_L) / L.KPC
qstar = brentq(lambda q: np.sqrt(KAP / L.Vpp(q)) - Lreq, 1e-4, 0.9)
P(f'   l_c = L at q = {qstar:.4f} a0 ; at the MW wall (0.046 a0) l_c = {np.sqrt(KAP/L.Vpp(0.046)):.3f} kpc ;'
  f' l_c spans {np.sqrt(KAP/L.Vpp(0.9)):.3f} - {np.sqrt(KAP/L.Vpp(1e-3)):.2f} kpc over q = 0.9 - 0.001 a0.')
P('   l_c depends on q, L does not: any equality is a choice of q, not a derivation [I].')
P(f'   Same for K_u/(kappa u_sat) = {Kur/(KAP*USAT_r):.1f} ~ 100 : a round number obtained by a choice of units, not derived [I].')

open('/home/claude/gkr/dossier_1245/V/v3_cohesion_out.txt', 'w').write('\n'.join(out) + '\n')
