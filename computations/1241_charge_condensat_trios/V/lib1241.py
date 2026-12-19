"""Dossier 1241 - verifier V. Constants and helpers (SI unless stated).

Reference values: gkr_v27_ref.tex (Action, constants table, rotor annex) and V reports 1232-1235.
  a0 = 1.132e-10 m/s^2, B = 6 a0, eps_L = B^2/(4 pi G)
  K_u = 4e29 J/m, sigma_* = 248 km/s, kappa = 0.1 kpc^2, Pi0 = 3.45e-15 J/m^3
  mass window of the charge from the convergence: 6-12 meV ; trio-pair scale 0.56 meV ; carrier threshold 2.7 meV
  Lyman-alpha bound on a contact self-interaction (v27, Action): kappa_eq < 2e-9 kpc^2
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
HBARC = HBAR * C

A0 = 1.132e-10
B = 6 * A0
EPS_L = B**2 / (4 * np.pi * G)            # J/m^3, vacuum energy carried by the rotors (v27)
KU = 4.0e29                               # J/m
SIGS = 248e3                              # m/s
KAPPA = 0.1 * KPC**2                      # m^2
KAPPA_LYA = 2e-9 * KPC**2                 # m^2, v27 bound on kappa_eq from the Lyman-alpha forest
PI0 = 3.45e-15                            # J/m^3
H0 = 67.4e3 / (1e3 * KPC)
RHO_CRIT = 3 * H0**2 / (8 * np.pi * G)
RHOBAR = 0.262 * RHO_CRIT                 # mean charge density today (as in 1235)

MSUN_KPC3 = MSUN / KPC**3
# representative charge densities (kg/m^3) and velocity dispersions (m/s)
SITES = [
    ("cosmic mean today", RHOBAR, None),
    ("Milky Way at r_ex (1234)", 1.73e4 * MSUN_KPC3, 150e3),
    ("galactic 1e-22", 1e-22, 150e3),
    ("solar neighbourhood ~0.01 Msun/pc^3", 0.01 * MSUN / PC**3, 150e3),
    ("dwarf centre 1e8 Msun/kpc^3", 1e8 * MSUN_KPC3, 10e3),
]

M_WINDOW = [6e-3, 9e-3, 12e-3]           # eV, pair mass window (convergence)
EPS_P = 0.56e-3                           # eV, v27 "binding energy" of the trio pair
E_CARRIER = 2.7e-3                        # eV, v27 threshold of the charged carrier


def kg(m_eV):
    return m_eV * EV / C**2


def a_scatt(m_t_eV, eb_eV):
    """two-body s-wave scattering length of a shallow bound state of two particles of mass m_t:
    E_b = hbar^2/(2 mu a^2), mu = m_t/2  ->  a = hbar/sqrt(m_t E_b)  (zero-range, non-relativistic)"""
    return HBAR / np.sqrt(kg(m_t_eV) * eb_eV * EV)


def kF(n_pairs, g=2):
    """Fermi wave number of the trio gas (2 trios per pair) spread over g internal states"""
    return (6 * np.pi**2 * 2 * n_pairs / g) ** (1 / 3)


def fermi_pressure(n_f_per_state, m_eV, g):
    """exact T=0 pressure of an ideal (relativistic) Fermi gas, g states, density per state n."""
    k = (6 * np.pi**2 * n_f_per_state) ** (1 / 3)
    mc = kg(m_eV) * C
    p = np.linspace(0, HBAR * k, 4001)
    e = np.sqrt((p * C) ** 2 + (mc * C) ** 2)
    integrand = p**2 * (p**2 * C**2 / e) / 3      # p v /3
    P = g / (2 * np.pi**2 * HBAR**3) * np.trapezoid(integrand, p)
    return P


def kappa_eq_from_a(a, m_eV):
    """contact P = 2 pi hbar^2 a n^2/m = 2 pi G kappa rho^2  ->  kappa_eq = hbar^2 a/(G m^3)"""
    return HBAR**2 * a / (G * kg(m_eV) ** 3)


def a_from_kappa(kap, m_eV):
    return kap * G * kg(m_eV) ** 3 / HBAR**2


def fermi_kinetic_energy(n_f_per_state, m_eV, g):
    """T=0 kinetic energy density (total minus rest energy) of an ideal relativistic Fermi gas"""
    k = (6 * np.pi**2 * n_f_per_state) ** (1 / 3)
    mc = kg(m_eV) * C
    p = np.linspace(0, HBAR * k, 4001)
    e = np.sqrt((p * C) ** 2 + (mc * C) ** 2) - mc * C
    return g / (2 * np.pi**2 * HBAR**3) * np.trapezoid(p**2 * e, p)
