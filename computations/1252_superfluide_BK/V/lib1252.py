"""Dossier 1252 - verifier V. Helpers for the Berezhiani-Khoury (BK) transposition.

Reuses lib1220 (constants, rotor law, NFW with Dutton-Maccio c200, Galaxy with Hernquist baryons).
SI quantum constants added here. Units of lib1220: kpc, km/s, Msun.
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1220/V')
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import lib1220 as L

G, FOURPIG, A0, SIGS, PI0, KU = L.G, L.FOURPIG, L.A0, L.SIGS, L.PI0, L.KU
NFW, Galaxy, V, dV, U1, q_law = L.NFW, L.Galaxy, L.V, L.dV, L.U1, L.q_law
RHOCRIT0, Ez, FB = L.RHOCRIT0, L.Ez, L.FB

# ---- SI ----
HBAR = 1.054571817e-34
HPL = 2 * np.pi * HBAR
EV = 1.602176634e-19
C_SI = 2.99792458e8
G_SI = 6.67430e-11
KPC_M = L.KPC_M
MSUN = L.MSUN
RHO_SI = MSUN / KPC_M**3          # kg/m^3 per Msun/kpc^3
ZETA32 = 2.6123753
GYR_S = 3.15576e16
T_AGE = 13.8 * GYR_S

RHO_NAIS = PI0 / SIGS**2          # birth density far from any charge (= 6.6 rho_crit)
RHOBAR_C = PI0 / (25.1 * SIGS**2) # mean charge density implied by the birth threshold


def m_kg(mc2_eV): return mc2_eV * EV / C_SI**2


def degeneracy(rho_msun_kpc3, sigma_kms, mc2_eV):
    """D = n lambda_T^3 / zeta(3/2), kT = m sigma^2 (1D dispersion). D > 1: Bose-condensed (T < T_c)."""
    m = m_kg(mc2_eV)
    lamT = HPL / (m * np.asarray(sigma_kms, float) * 1e3 * np.sqrt(2 * np.pi))
    n = np.asarray(rho_msun_kpc3, float) * RHO_SI / m
    return n * lamT**3 / ZETA32


def sigma_crit(rho_msun_kpc3, mc2_eV):
    """1D dispersion (km/s) at which T = T_c for density rho."""
    m = m_kg(mc2_eV)
    n = np.asarray(rho_msun_kpc3, float) * RHO_SI / m
    # n (h/(m s sqrt(2pi)))^3 = zeta  ->  s = h n^{1/3} / (m sqrt(2pi) zeta^{1/3})
    return HPL * n**(1 / 3) / (m * np.sqrt(2 * np.pi) * ZETA32**(1 / 3)) / 1e3


def cross_section_contact(mc2_eV, kappa_kpc2=0.1, lam=1.0):
    """v27 annex 'Collisions de deux quanta': a = G kappa lam^3 m^3 / hbar^2, sigma = 8 pi a^2 (SI, m^2)."""
    m = m_kg(mc2_eV)
    a = G_SI * kappa_kpc2 * KPC_M**2 * lam**3 * m**3 / HBAR**2
    return 8 * np.pi * a**2, a


def rate(rho_msun_kpc3, v_kms, mc2_eV, kappa_kpc2=0.1, lam=1.0, bose=True):
    """Collision rate Gamma (1/s) = N_occ v rho (sigma/m)  (BFK 2018 eqs. 15-16, N_occ = (rho/m)(h/(m v))^3)."""
    m = m_kg(mc2_eV)
    sig, _ = cross_section_contact(mc2_eV, kappa_kpc2, lam)
    rho = np.asarray(rho_msun_kpc3, float) * RHO_SI
    v = np.asarray(v_kms, float) * 1e3
    nocc = (rho / m) * (HPL / (m * v))**3 if bose else 1.0
    return nocc * v * rho * sig / m, nocc


# ---- Jeans dispersion of an isotropic tracer rho_t in potential of (NFW + Hernquist baryons) ----
def jeans_sigma(r, rho_t, Mtot):
    """sigma_r^2(r) = (1/rho_t(r)) int_r^inf rho_t(r') G M(r')/r'^2 dr'  (km/s)."""
    def integrand(x): return rho_t(x) * G * Mtot(x) / x**2
    val = quad(integrand, r, 200 * r, limit=400)[0] + quad(integrand, 200 * r, 1e6, limit=200)[0]
    return np.sqrt(val / rho_t(r))


class Halo:
    """Inherited halo (charge = (1-fb) NFW) + Hernquist baryons."""
    def __init__(self, M200, Mb, ab, name=''):
        self.n = NFW(M200)
        self.Mb, self.ab, self.name = Mb, ab, name
    def rho_c(self, r): return (1 - FB) * self.n.rho(r)
    def Mtot(self, r): return (1 - FB) * self.n.M(r) + self.Mb * r**2 / (r + self.ab)**2
    def Vc(self, r): return np.sqrt(G * self.Mtot(r) / r)
    def sigma(self, r): return jeans_sigma(r, self.rho_c, self.Mtot)
    def R200m(self):
        rhom = 0.315 * RHOCRIT0
        return brentq(lambda R: self.n.M(R) - 200 * rhom * 4 * np.pi / 3 * R**3, 1.0, 1e4)


# objects (M200 from 1240/1248 conventions, Kravtsov; Read et al. 2019 for the dwarfs)
OBJECTS = [
    ('Voie lactee', 1.2e12, 6e10, 3.0),
    ('Grand Nuage (isole)', 1.6e11, 3.2e9, 1.0),
    ('M33 (halo 2.5e11)', 2.5e11, 8.6e9, 1.4),
    ('M33 (halo 4.3e11)', 4.3e11, 8.6e9, 1.4),
    ('naine 1e10 (halo)', 1.0e10, 1e8, 0.4),
    ('WLM', 8.3e9, 7e7, 0.5),
    ('Aquarius', 6.8e8, 4e6, 0.3),
]
GROUPS = [('groupe 5e12', 5e12, 1.5e11, 5.0), ('groupe 1.2e13', 1.2e13, 3e11, 8.0),
          ('groupe 2.5e13', 2.5e13, 5e11, 10.0), ('amas 1e14', 1e14, 1.5e12, 15.0),
          ('amas 1e15', 1e15, 1.5e13, 30.0)]
