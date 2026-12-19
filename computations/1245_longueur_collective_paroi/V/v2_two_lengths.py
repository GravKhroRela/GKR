"""Q2 - the polarized / non-polarized interface as a two-length Ginzburg-Landau interface.

coherence  <-> l = sqrt(K_u/Pi0) (and the local L_u)
penetration <-> healing length of the support field / charge: l_c^2 = kappa lam^3 / Q_ss(lam, q),
                Q_ss = lam U1''(q) + lam(1-lam) - 1  (= V''(q) at lam = 1 ; < 0 => Jeans, no restoring force)
                and the vacuum transverse length l_v = sqrt(kappa lam / m)   (v1)
Then: kappa_GL, energy criterion, and the wall when the bare K_u is removed (K_u -> 0).
"""
import sys
import numpy as np
from scipy.integrate import quad

sys.path.insert(0, '/home/claude/gkr/dossier_1245/V')
import lib1245 as L

out = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    out.append(s)


OM = 0.315


def Hz(z):
    return L.H0 * np.sqrt(OM * (1 + z)**3 + 1 - OM)


P('=' * 78)
P('v2_two_lengths : Q2')
P('=' * 78)

# ---------------------------------------------------------------- A. l and the identity l H
P('\nA. Coherence length l = sqrt(K_u/Pi0) and the identity behind l H = 23.5 km/s')
for K in (L.KU, L.KU_165):
    l = L.ell_wall(K)
    lH = l * L.H0
    id1 = 2 * np.pi * L.V_inf(K) / np.sqrt(3 * L.f_birth())
    id2 = (4 / (3 * L.C)) * np.sqrt(np.pi * L.G * K / L.LKH)
    P(f'  K_u={K:.3g} J/m : Pi0={L.Pi0():.4e} J/m3  l={l/L.KPC:.2f} kpc  lH={lH/1e3:.3f} km/s'
      f'  2piV_inf/sqrt(3f_n)={id1/1e3:.3f}  (4/3c)sqrt(pi G K_u/lam_kh)={id2/1e3:.3f}')
P('  => l H = (4/3c) sqrt(pi G K_u / lam_kh): only K_u [A] and alpha [P]; sigma* drops out [D, N].')
for z in (0, 1, 2, 5):
    P(f'     z={z}: l = {L.ell_wall(L.KU, Hz(z))/L.KPC:7.1f} kpc   l H(z) = {L.ell_wall(L.KU, Hz(z))*Hz(z)/1e3:.3f} km/s')

# local coherence length near lam = 1 : L_u = (sqrt2/pi) sqrt(K_u / sigma*^2 rho)
Pi0r = L.Pi0() / L.E_UNIT                     # Pi0 x 4piG / a0^2
Kur = L.KU / L.K_UNIT                         # K_u in a0^2 kpc^2 / 4piG
P(f'\n  reduced: Pi0 = {Pi0r:.4e} a0^2/4piG ; K_u = {Kur:.3f} a0^2 kpc^2/4piG ; kappa eps_L = {0.1*36:.2f} ; sigma*^2/a0 = {L.S_STAR:.3f} kpc')
for name, rho_fac in (('birth (rho_nais)', 1.0), ('coexistence 0.5 rho_nais', 0.5)):
    Lu = np.sqrt(2) / np.pi * np.sqrt(L.KU / (L.Pi0() * rho_fac)) / L.KPC
    P(f'  L_u at {name:26s}: {Lu:7.1f} kpc   sqrt(K_u/sigma*^2 rho) = {np.sqrt(L.KU/(L.Pi0()*rho_fac))/L.KPC:7.1f} kpc')

# ---------------------------------------------------------------- B. penetration-like lengths
P('\nB. Healing length of the support field / charge (London analogue), l_c^2 = kappa lam^3 / Q_ss')


def Qss(lam, q):
    return lam * L.U1pp(q) + lam * (1 - lam) - 1


P('   q/a0     lam   Q_ss        l_c [kpc] (Q_ss<0 => Jeans length)   l_c / l')
l0 = L.ell_wall() / L.KPC
for q in (1e-3, 0.01, 0.046, 0.1, 0.3, 0.6):
    for lam in (1.0, 0.75, 0.5):
        Qs = Qss(lam, q)
        lc = np.sqrt(0.1 * lam**3 / abs(Qs))
        tag = 'restoring' if Qs > 0 else 'JEANS'
        P(f'   {q:6.3f}  {lam:4.2f}  {Qs: .4e}  {lc:8.3f}  {tag:9s}              {lc/l0:.2e}')
P('   lam = 1: l_c = sqrt(kappa/V\'\'(q)) ~ sqrt(kappa a0/2q) diverges at zero field (critical point, omega_p = 0).')
P(f'   l_c = l = {l0:.0f} kpc would need q = kappa a0/(2 l^2) = {0.1/(2*l0**2):.2e} a0 at the wall (MW at 349 kpc: q ~ 1e-2 a0).')
qMW = 0.046
lcMW = np.sqrt(0.1 / L.Vpp(qMW))
P(f'\n   Milky Way wall (q = 0.046 a0, v27): V\'\'={L.Vpp(qMW):.4f}, l_c = {lcMW:.3f} kpc ; kappa_GL = l_c/l = {lcMW/l0:.2e}'
  f' ; l_c/L_u(coex) = {lcMW/(2/np.pi*l0):.2e}  (type I threshold 1/sqrt2 = 0.707)')

# ---------------------------------------------------------------- C. energy criterion (charge free to move)
P('\nC. Energy criterion: charge-channel gradient term versus the K_u term (wide wall, l >> l_c)')
P('   K_ph/K_lam = pi^2 N lam(1-lam) / Q_ss/lam^2 ... evaluated as (sigma*^4/4piG)/(Q_ss/lam^2) / (K_u/(2pi^2 lam(1-lam)))')
N = L.N_sort()
P(f'   N = sigma*^4/(4 pi G K_u) = {N:.3f}')
for q in (0.046, 0.1, 0.3):
    for lam in (0.9, 0.5):
        # charge channel at long wavelength: K_ph = (1/2) s*^2 / (Q_ss) in reduced units, s* = sigma*^2/a0 ; coupling i s* k on sigma
        Qs = Qss(lam, q)
        Kph = 0.5 * L.S_STAR**2 / Qs              # coefficient of k^2 |dlam|^2 /2 ... in reduced units (a0^2 kpc^2/4piG)
        Klam = Kur / (2 * np.pi**2 * lam * (1 - lam))
        P(f'   q={q:5.3f} lam={lam:4.2f}: Q_ss={Qs: .3e}  K_ph/K_lam = {Kph/Klam: .1f}' + ('  (Q_ss<0: no static minimum, Jeans)' if Qs < 0 else ''))
P('   At lam = 1 (domain side) the ratio is pi^2 N lam(1-lam)/V\'\' -> the v27 clumping number (43-270) ; inside the')
P('   wall (lam < 1, weak field) Q_ss < 0: the charge is self-gravitating (support no longer compensates), the second')
P('   length is a Jeans length, not a penetration depth: the GL type I/II dichotomy does not apply as such.')

# ---------------------------------------------------------------- D. the wall with K_u -> 0
P('\nD. Planar wall at coexistence with the bare K_u removed: stiffness only from cohesion on lam P_c (k // q)')
P('   E(lam) x 4piG = lam(1-lam)[Pi0/(2(1+lam)) + q^2/2] ;  gradient: (kappa/2) lam q^2 |lam\'|^2')


def wall(q, Pi_r, K_mode, kappa=0.1):
    E = lambda lam: lam * (1 - lam) * (Pi_r / (2 * (1 + lam)) + q**2 / 2)
    if K_mode == 'coh':
        K = lambda lam: 0.5 * kappa * lam * q**2
    else:
        K = lambda lam: Kur / (2 * np.pi**2 * lam * (1 - lam))
    width = quad(lambda lam: np.sqrt(K(lam) / E(lam)), 0.1, 0.9)[0]
    tension = quad(lambda lam: 2 * np.sqrt(K(lam) * E(lam)), 0, 1)[0]
    return width, tension


qPi = np.sqrt(Pi0r)
P(f'   q_Pi = sqrt(4 pi G Pi0) = {qPi:.4f} a0 (field where q^2/2 = Pi0)')
P('   q/a0      width10-90 [kpc] (coh)   width (K_u, v27)   tension ratio coh/K_u')
for q in (1e-4, 1e-3, 0.005, 0.015, 0.046, 0.1, 0.5, 0.9):
    wc, tc = wall(q, Pi0r, 'coh')
    wk, tk = wall(q, Pi0r, 'Ku')
    P(f'   {q:7.4f}   {wc:12.4f}              {wk:10.1f}         {tc/tk:.2e}')
P('\n   Scaling with H (z = 0, 1, 2), coh-only width [kpc]:')
for q in (1e-3, 0.046):
    ws = []
    for z in (0, 1, 2):
        Pr = L.Pi0(Hz(z)) / L.E_UNIT
        ws.append(wall(q, Pr, 'coh')[0])
    P(f'   q={q:6.3f}: ' + '  '.join(f'{w:.4f}' for w in ws) + f'   ratio z=2/z=0 = {ws[2]/ws[0]:.3f} (1/H would give {L.H0/Hz(2):.3f})')
P('   => with K_u -> 0 the wall is <= ~sqrt(kappa) thick (field-dominated, independent of H) ;')
P('      it scales as 1/H only for q << q_Pi, where it is far thinner still. Never ~350 kpc [D, N].')
P('   At the pole the cohesive stiffness in u is pi^2 kappa lam^2 (1-lam) q^2 / 4piG -> 0: no Hardy barrier, V_inf -> 0.')

# ---------------------------------------------------------------- E. collective lengths scaling as 1/H
P('\nE. Collective lengths of the action that scale as 1/H (z = 0)')
H = L.H0
rho_n = L.Pi0() / L.SIGS**2
omJ = np.sqrt(4 * np.pi * L.G * rho_n)
cands = [('sigma*/omega_J(rho_nais) = sqrt(N) l', L.SIGS / omJ),
         ('V_inf/omega_J(rho_nais)', L.V_inf() / omJ),
         ('clock stiffness sqrt(P lam_kh/Pi0) = (sqrt2/3)c/H', np.sqrt(L.P_PL * L.LKH / L.Pi0())),
         ('sigma*/H', L.SIGS / H),
         ('c sqrt(lam_kh)/H', L.C * np.sqrt(L.LKH) / H),
         ('l = sqrt(K_u/Pi0) (needs K_u)', L.ell_wall())]
for name, val in cands:
    P(f'   {name:52s} {val/L.KPC:12.1f} kpc   (x{val/L.ell_wall():.3g} l)')
P(f'   omega_J(rho_nais)/H = {omJ/H:.4f} = sqrt(3 f_n /2) = {np.sqrt(1.5*L.f_birth()):.4f}')
P('   Only sigma*/omega_J is collective (charge channel, 1243 d2) and it is x sqrt(N) = 3.36 too long and of the wrong sign.')

open('/home/claude/gkr/dossier_1245/V/v2_two_lengths_out.txt', 'w').write('\n'.join(out) + '\n')
