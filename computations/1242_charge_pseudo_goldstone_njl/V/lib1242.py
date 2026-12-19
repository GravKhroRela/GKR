"""Dossier 1242 - verifier V. Constants and helpers.

Natural units (hbar = c = 1, energies in eV) for the chiral sector; SI for GKR quantities.
GKR reference values (gkr_v27_ref.tex, ref_V_1241.md):
  a0 = 1.132e-10 m/s^2, B = 6 a0, eps_L = B^2/(4 pi G) ; K_u = 4e29 J/m ; sigma_* = 248 km/s ;
  kappa = 0.1 kpc^2 ; Pi0 = 3.45e-15 J/m^3 ; Lyman-alpha bound kappa_eq < 2e-9 kpc^2 (v27) ;
  pair mass window m_p = 6-12 meV.
"""
import numpy as np

HBAR = 1.054571817e-34
C = 2.99792458e8
G = 6.6743e-11
EV = 1.602176634e-19
KB = 1.380649e-23
KPC = 3.0857e19
PC = KPC / 1e3
MSUN = 1.98892e30
HBARC_EVM = HBAR * C / EV          # 1.97327e-7 eV m

A0 = 1.132e-10
B = 6 * A0
EPS_L = B**2 / (4 * np.pi * G)     # J/m^3
KU = 4.0e29                        # J/m
SIGS = 248e3                       # m/s
KAPPA = 0.1 * KPC**2               # m^2
KAPPA_LYA = 2e-9 * KPC**2          # m^2
PI0 = 3.45e-15                     # J/m^3
H0 = 67.4e3 / (1e3 * KPC)
RHO_CRIT = 3 * H0**2 / (8 * np.pi * G)
RHOBAR = 0.262 * RHO_CRIT          # mean charge density today (as in 1235, 1241)
T_CMB = 2.7255                     # K

MSUN_KPC3 = MSUN / KPC**3
SITES = [
    ("cosmic mean today", RHOBAR),
    ("Milky Way at r_ex", 1.73e4 * MSUN_KPC3),
    ("galactic 1e-22", 1e-22),
    ("dwarf centre 7e-21", 7e-21),
]
M_WINDOW = [6e-3, 9e-3, 12e-3]     # eV


def J_to_eV4(eps):
    """energy density J/m^3 -> eV^4"""
    return eps / EV * HBARC_EVM**3


def rho_to_eV4(rho):
    """mass density kg/m^3 -> energy density in eV^4"""
    return J_to_eV4(rho * C**2)


def length_from_inv_eV(x):
    """1/eV -> m"""
    return x * HBARC_EVM


def kg(m_eV):
    return m_eV * EV / C**2


def kappa_eq_from_a(a, m_eV):
    """contact P = 2 pi hbar^2 a n^2/m = 2 pi G kappa rho^2 -> kappa_eq = hbar^2 a/(G m^3)  (SI, a in m)"""
    return HBAR**2 * a / (G * kg(m_eV) ** 3)


def a_from_kappa(kap, m_eV):
    return kap * G * kg(m_eV) ** 3 / HBAR**2


def a_weinberg_I2(m_eV, f_eV):
    """|a| of the I=2 (pi+ pi+) S-wave scattering length at leading order, m/(16 pi f^2), in metres.
    f normalised as f_pi = 92.4 MeV in QCD.  Repulsive (positive in the atomic convention)."""
    return m_eV / (16 * np.pi * f_eV**2) * HBARC_EVM


def a_weinberg_I0(m_eV, f_eV):
    """I=0 S-wave scattering length 7 m/(32 pi f^2), attractive (particle-physics sign +), metres"""
    return 7 * m_eV / (32 * np.pi * f_eV**2) * HBARC_EVM


# ---------- NJL (3-momentum cutoff, N internal 'colour' states, Nf = 2) ----------
def njl_I1(M, Lam):
    """int d^3p/(2pi)^3 1/(2E)  (natural units)"""
    s = np.sqrt(Lam**2 + M**2)
    return (Lam * s - M**2 * np.arcsinh(Lam / M)) / (8 * np.pi**2)


def njl_J(M, Lam):
    """int d^3p/(2pi)^3 1/(4E^3)"""
    s = np.sqrt(Lam**2 + M**2)
    return (np.arcsinh(Lam / M) - Lam / s) / (8 * np.pi**2)


def njl_fpi2(M, Lam, N):
    """chiral-limit f^2 = 4 N M^2 J"""
    return 4 * N * M**2 * njl_J(M, Lam)


def njl_condensate(M, Lam, N):
    """|<psibar psi>| per flavour = 4 N M I1"""
    return 4 * N * M * njl_I1(M, Lam)


def njl_mass_from_coupling(GL2, Lam, N, Nf=2, m0=0.0):
    """solve M = m0 + 8 G N Nf M I1(M)  (G = GL2/Lam^2)"""
    from scipy.optimize import brentq
    Gc = GL2 / Lam**2
    f = lambda M: M - m0 - 8 * Gc * N * Nf * M * njl_I1(M, Lam)
    return brentq(f, 1e-9 * Lam, 5 * Lam)
