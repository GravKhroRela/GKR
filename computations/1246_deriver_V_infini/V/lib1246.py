"""Dossier 1246 - verifier V. Constants (SI) and helpers: deriving V_inf (dwarf threshold) without K_u?

Values from gkr_v27_ref.tex (table of constants, notation table, annex 'Selection des phases'):
  a0 = 1.132e-10 m/s^2 ; alpha = 3e-6 ; lambda_kh = alpha/(1-2 alpha) ; P = c^4/(8 pi G)
  Pi0 = (P/2) lambda_kh 9 H^2/c^2 = sigma*^2 rho_birth ; rho_birth = f_n rho_crit, f_n = 3 lambda_kh c^2/(2 sigma*^2)
  sigma* = 248 km/s [A] ; K_u ~ 4e29 J/m [A] (3.94e29 gives V_inf = 16.5 km/s) ; kappa = 0.1 kpc^2 [A]
  Hardy threshold (v27): V_inf = (2 G K_u / (pi sigma*^2))^(1/2)
Same numbers as dossier_1243/V/lib1243.py (re-typed here, not imported, and cross-checked in v1).
"""
import numpy as np

HBAR = 1.054571817e-34
C = 2.99792458e8
G = 6.6743e-11
EV = 1.602176634e-19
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
P_PL = C**4 / (8 * np.pi * G)
ALPHA = 3e-6
LKH = ALPHA / (1 - 2 * ALPHA)
SIGS = 248e3
KU_V27 = 3.94e29          # value that gives V_inf = 16.5 km/s exactly
KAPPA = 0.1 * KPC**2
ELL_PSI = 0.5 * PC
H0 = 67.4 * KMS / MPC
H_LAM = 57.1 * KMS / MPC  # deduced from a0 in the v27 table
OMEGA_M = 0.315
OMEGA_L = 1 - OMEGA_M
V_TARGET = 16.5e3         # V_inf of the v27
V_LMC_MIN = 5.76e3        # K_u >~ 0.12 K_u,v27 (dossier 1240), central value
V_AQR_MAX = 10.8e3        # optional upper bound: Aquarius polarisable (dossier 1237)


def Ez(z):
    return np.sqrt(OMEGA_M * (1 + z)**3 + OMEGA_L)


def Hz(z):
    return H0 * Ez(z)


def rho_crit(H=H0):
    return 3 * H**2 / (8 * np.pi * G)


def Pi0(H=H0, lkh=LKH):
    return 0.5 * P_PL * lkh * 9 * H**2 / C**2


def f_birth(sig=SIGS, lkh=LKH):
    return 3 * lkh * C**2 / (2 * sig**2)


def rho_birth(H=H0, sig=SIGS):
    return Pi0(H) / sig**2


def omega_J(H=H0, sig=SIGS):
    """Jeans rate at the birth density"""
    return np.sqrt(4 * np.pi * G * rho_birth(H, sig))


def V_inf(K, sig=SIGS):
    return np.sqrt(2 * G * K / (np.pi * sig**2))


def K_from_V(V, sig=SIGS):
    return np.pi * sig**2 * V**2 / (2 * G)


def ell_wall(K, H=H0):
    return np.sqrt(K / Pi0(H))


def N_sort(K, sig=SIGS):
    return sig**4 / (4 * np.pi * G * K)


# rotor potential (units a0), uniform layer measure on [0, 1/3]; V = U1 - p^2/2
def U1_reduced(p):
    s = np.sqrt(1 - p)
    return p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)


def Vcal(p):
    return U1_reduced(p) - p**2 / 2


def Vpp(p, h=1e-5):
    return (Vcal(p + h) - 2 * Vcal(p) + Vcal(p - h)) / h**2


def kms(v):
    return v / KMS
