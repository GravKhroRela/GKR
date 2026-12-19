"""Dossier 1235 - verifier V. Constants and small helpers (SI unless stated).

Reference values from gkr_v27_ref.tex (table of constants) and the V reports 1232-1234:
  a0 = 1.132e-10 m/s^2, B = 6 a0, eps_L = B^2/(4 pi G) (vacuum energy carried by the rotors)
  K_u = 4e29 J/m (3.94e29 gives V_inf = 16.5 km/s), sigma_* = 248 km/s, kappa = 0.1 kpc^2,
  Pi0 = 3.45e-15 J/m^3, alpha = 3e-6, gamma = 1e-7, ell_Psi = 0.5 pc.
"""
import numpy as np

HBAR = 1.054571817e-34
C = 2.99792458e8
G = 6.6743e-11
EV = 1.602176634e-19
KPC = 3.0857e19
PC = KPC / 1e3
MSUN = 1.98892e30
YR = 3.15576e7
GYR = 1e9 * YR
LP = np.sqrt(HBAR * G / C**3)            # Planck length
HBARC = HBAR * C

A0 = 1.132e-10
B = 6 * A0
EPS_L = B**2 / (4 * np.pi * G)            # J/m^3
KU = 4.0e29                               # J/m
KU_165 = 3.94e29                          # value giving V_inf = 16.5 km/s
SIGS = 248e3                              # m/s
KAPPA = 0.1 * KPC**2                      # m^2
PI0 = 3.45e-15                            # J/m^3
ALPHA = 3e-6
GAMMA = 1e-7
ELL_PSI = 0.5 * PC
H0 = 67.4e3 / (1e3 * KPC)                 # s^-1
RHO_CRIT = 3 * H0**2 / (8 * np.pi * G)    # kg/m^3
RHOBAR = 0.262 * RHO_CRIT                 # mean charge density implied by the birth threshold (v27)
EPS_P = 0.56e-3 * EV                      # trio-pair binding energy (v27 annex, [Ca])

MSUN_KPC3 = MSUN / KPC**3                 # 1 Msun/kpc^3 in kg/m^3
RHO_REX_MW = 1.73e4 * MSUN_KPC3           # charge density at r_ex for the Milky Way law profile (1234)


def ell_wall(K=KU):
    return np.sqrt(K / PI0)


def V_inf(K=KU):
    """Hardy threshold of an isothermal halo, v27: V_inf = (2 G K / pi sigma*^2)^(1/2)"""
    return np.sqrt(2 * G * K / (np.pi * SIGS**2))


def mass_kg(m_eV):
    return m_eV * EV / C**2


def lambda_C(m_eV):
    """reduced Compton length hbar/(m c)"""
    return HBARC / (m_eV * EV)


def K_charge(rho, m_eV):
    """Candidate A: Fisher-Rao stiffness of an internal two-state spinor of the condensate,
    K_A = (pi^2/4) hbar^2 rho / m^2 = (pi^2/4) rho c^2 lambda_C^2."""
    return np.pi**2 / 4 * rho * C**2 * lambda_C(m_eV)**2


def m_for_K(rho, K=KU):
    """mass (eV) such that K_A(rho, m) = K"""
    lam = np.sqrt(4 * K / (np.pi**2 * rho * C**2))
    return HBARC / lam / EV


def fmt(x, n=3):
    return f"{x:.{n}g}"
