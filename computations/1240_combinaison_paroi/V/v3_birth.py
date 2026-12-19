"""1240 / V - Q3 (a): birth activity through cosmic time, with ell(z) = ell0/E(z) and Pi(z) = Pi0 E^2(z) (1229).

Birth region of an NFW halo (Dutton-Maccio c(M,z), Fakhouri+2010 mean growth): (1-f_b) rho_NFW > Pi0(z)/sig*^2,
field cost ignored (generous, as in 1234). Q_b(z) = (4 pi/3) r_b^3, lam = 1 inside.
Minimal held activity Q_min(z) = q(c(z)) ell(z)^3, with the vacuum family of 1237 (wall units, universal) and the
ceiling of the far fond c(z) = 1 - sig*^2 rhobar(z)/Pi(z) = 1 - (1+z)^3/(25.1 E^2).
Two histories: (i) activity created once at z_b and conserved ; (ii) ratchet: Q(z) = max_{z' >= z} Q_b(z').
Run: python3 -I v3_birth.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1240/V'); sys.path.insert(0, '/home/claude/gkr/dossier_1239/V'); sys.path.insert(0, '/home/claude/gkr/dossier_1229/V'); sys.path.insert(0, '/home/claude/gkr/dossier_1231/V'); sys.path.insert(0, '/home/claude/gkr/dossier_1230/V')
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from lib1229 import NFW, Ez, Pi0, SIGS, FB, KU, PI0, G
from lib1239 import Mdot_F10

out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

OM, OL = 0.315, 0.685
H0G = 67.4 / 977.8
ELL0_1 = np.sqrt(KU / PI0)
# vacuum family (1237, k = 0.2, ell = 155.9 kpc): mu -> Q ; converted to wall units
ell02 = np.sqrt(0.2 * KU / PI0)
VAC_MU = np.array([0.6, 0.7, 0.8, 0.9, 0.94, 0.96])
VAC_Q = np.array([2.421e9, 3.126e8, 9.468e7, 4.143e7, 3.308e7, 3.121e7]) / ell02**3


def qmin_wall(c):
    """minimal Q/ell^3 on the stable branch with mu <= c (ceiling)"""
    c = min(c, 0.96)
    return np.exp(np.interp(c, VAC_MU, np.log(VAC_Q)))


def history(M0, kind='mean', zmax=10.0):
    def rhs(z, y):
        M = np.exp(y[0])
        dtdz = -1.0 / ((1 + z) * H0G * np.sqrt(OM * (1 + z)**3 + OL))
        return [Mdot_F10(M, kind, z) * dtdz / M]
    sol = solve_ivp(rhs, (0, zmax), [np.log(M0)], dense_output=True, rtol=1e-8)
    return lambda z: float(np.exp(sol.sol(z)[0]))


def Qbirth(M, z):
    H = NFW(M, z)
    rb = Pi0(z) / SIGS**2
    rn = brentq(lambda r: (1 - FB) * H.rho(r) - rb, 1e-3 * H.R200, 50 * H.R200)
    return 4 * np.pi / 3 * rn**3, rn / H.R200


P('# ceiling c(z) and Q_min(z)/ell0^3 (wall units, ell(z) = ell0/E(z))')
for z in (0, 0.5, 1, 2, 3, 5, 7):
    c = 1 - (1 + z)**3 / (25.1 * Ez(z)**2)
    P('  z=%3.1f E=%6.2f c(z)=%.3f  q_min=%.2f  Q_min(z)/Q_min(0) = %.2e' % (z, Ez(z), c, qmin_wall(c),
                                                                         qmin_wall(c) / Ez(z)**3 / qmin_wall(0.96)))
zs = [7, 5, 3, 2, 1, 0.5, 0]
for k in (0.2, 0.12):
    ell0 = ELL0_1 * np.sqrt(k)
    P('\n# k = %.2f : ell0 = %.0f kpc, Q_min(0) = %.2e kpc^3' % (k, ell0, qmin_wall(0.96) * ell0**3))
    for M0 in (1e10, 1e11, 1e12, 3e12):
        Mz = history(M0)
        P('  M200(z=0) = %.0e :' % M0)
        P('    z    M200(z)    r_b/R200   Q_b(z)     Q_min(z)   Q_b/Q_min | conserved since z=7: Q/Q_min(z) | ratchet Q/Q_min(z)')
        Qb7 = Qbirth(Mz(7.0), 7.0)[0]
        run = 0.0
        for z in zs:
            Qb, xr = Qbirth(Mz(z), z)
            c = 1 - (1 + z)**3 / (25.1 * Ez(z)**2)
            Qm = qmin_wall(c) * (ell0 / Ez(z))**3
            run = max(run, Qb)
            P('    %3.1f  %.2e   %.2f      %.2e   %.2e   %8.2f  |  %8.3f  |  %8.3f' % (z, Mz(z), xr, Qb, Qm, Qb / Qm, Qb7 / Qm, run / Qm))
P('\n# scaling check: Q_b at fixed M ~ M/E^2 (autosimilar r_b/R200) ; Q_min ~ E^-3 ; ratio ~ M(z) E(z)')
open('/home/claude/gkr/dossier_1240/V/v3_birth_out.txt', 'w').write('\n'.join(out) + '\n')
