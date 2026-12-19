"""Dossier 1243 - verifier V. Constants (SI) and helpers for the selection sector.

Reference values from gkr_v27_ref.tex (table of constants, notation table, annex 'Selection des phases'):
  a0 = 1.132e-10 m/s^2, B = 6 a0, eps_L = B^2/(4 pi G)
  alpha = 3e-6, lambda_kh = alpha/(1-2 alpha), P = c^4/(8 pi G)
  Pi0 = (P/2) lambda_kh 9 H^2/c^2  (= 3.45e-15 J/m^3 for H0 = 67.4 km/s/Mpc)
  sigma_* = 248 km/s [A], K_u = 4e29 J/m [A] (3.94e29 gives V_inf = 16.5 km/s), kappa = 0.1 kpc^2 [A]
  ell_Psi = 0.5 pc (smoothing), ell = sqrt(K_u/Pi0) ~ 349 kpc.
"""
import numpy as np

HBAR = 1.054571817e-34
C = 2.99792458e8
G = 6.6743e-11
KPC = 3.0857e19
MPC = 1e3 * KPC
PC = KPC / 1e3
MSUN = 1.98892e30
YR = 3.15576e7
GYR = 1e9 * YR
KMS = 1e3

A0 = 1.132e-10
B = 6 * A0
EPS_L = B**2 / (4 * np.pi * G)
P_PL = C**4 / (8 * np.pi * G)            # P = c^4/(8 pi G)
ALPHA = 3e-6
LKH = ALPHA / (1 - 2 * ALPHA)
SIGS = 248e3
KU = 4.0e29
KU_165 = 3.94e29
KAPPA = 0.1 * KPC**2
ELL_PSI = 0.5 * PC
H0_KMS_MPC = 67.4
H0 = H0_KMS_MPC * KMS / MPC
H_LAM = 57.1 * KMS / MPC                  # H_Lambda deduced from a0 (v27 table)
OMEGA_M = 0.315                           # Planck-like, for H(z) only
OMEGA_L = 1 - OMEGA_M


def Hz(z):
    return H0 * np.sqrt(OMEGA_M * (1 + z)**3 + OMEGA_L)


def rho_crit(H=H0):
    return 3 * H**2 / (8 * np.pi * G)


def Pi0(H=H0, lkh=LKH):
    """expansion penalty scale, v27: Pi0 = (P/2) lambda_kh 9 H^2 / c^2"""
    return 0.5 * P_PL * lkh * 9 * H**2 / C**2


def ell_wall(K=KU, H=H0):
    return np.sqrt(K / Pi0(H))


def V_inf(K=KU, sig=SIGS):
    """Hardy threshold of an isothermal halo (v27): V_inf = (2 G K / pi sigma*^2)^(1/2)"""
    return np.sqrt(2 * G * K / (np.pi * sig**2))


def K_from_Vinf(V, sig=SIGS):
    return np.pi * sig**2 * V**2 / (2 * G)


def N_sort(K=KU, sig=SIGS):
    """the dwarf-sorting number of the v27: sigma*^4/(4 pi G K_u) = sigma*^2/(2 pi^2 V_inf^2) ~ 11"""
    return sig**4 / (4 * np.pi * G * K)


def f_birth(sig=SIGS, lkh=LKH):
    """rho_birth/rho_crit = 3 lambda_kh c^2 / (2 sigma*^2) ~ 6.6 (v27 annex, autosimilar selection)"""
    return 3 * lkh * C**2 / (2 * sig**2)


# rotor layers (units of B), uniform measure on [0, 1/3]
def Gtilde(y):
    return y**3 - ((1 + 9 * y**2)**1.5 - 1) / 27


def U1_reduced(p):
    """U1(p)/a0^2 for p in units of a0 (closed form of the v27, s = sqrt(1-p))"""
    s = np.sqrt(1 - p)
    return p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)


def Vpp_reduced(p, h=1e-5):
    """V''(p) with V = U1 - p^2/2 (dimensionless; p in units of a0)"""
    V = lambda x: U1_reduced(x) - x**2 / 2
    return (V(p + h) - 2 * V(p) + V(p - h)) / h**2


def fmt(x, n=3):
    return f"{x:.{n}g}"
