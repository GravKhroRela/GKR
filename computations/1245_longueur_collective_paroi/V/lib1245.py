"""Dossier 1245 - verifier V. Constants and helpers (own copy, values as in dossier_1243/V/lib1243.py).

Reduced units used throughout the kernel calculations:
  fields (q, x = 4 pi G X) in units of a0 ; lengths in kpc ;
  energy densities multiplied by 4 pi G, in units of a0^2 ;
  stiffness K (J/m) <-> [a0^2 kpc^2 / (4 pi G)] via K_UNIT below.

Rotor potential (v27, eq. U1): U1(p) = p^2 [4(2+s)/(3(1+s)^2) - 1/2], s = sqrt(1 - p/a0)
  V = U1 - p^2/2, V'(p) = 2p(1/s - 1), V''(p) = 1/s + 1/s^3 - 2
Partial activity (v27, [D]): U_lam(lam q) = lam U1(q) + lam(1-lam) q^2/2
  => U_lam(p) = lam U1(p/lam) + (1-lam) p^2/(2 lam)
"""
import numpy as np

C = 2.99792458e8
G = 6.6743e-11
KPC = 3.0857e19
MPC = 1e3 * KPC
PC = KPC / 1e3
KMS = 1e3

A0 = 1.132e-10
B = 6 * A0
EPS_L = B**2 / (4 * np.pi * G)
P_PL = C**4 / (8 * np.pi * G)
ALPHA = 3e-6
LKH = ALPHA / (1 - 2 * ALPHA)
SIGS = 248e3
KU = 4.0e29
KU_165 = 3.94e29
KAPPA_KPC2 = 0.1
KAPPA = KAPPA_KPC2 * KPC**2
ELL_PSI = 0.5 * PC
H0 = 67.4 * KMS / MPC

# reduced-unit conversions
E_UNIT = A0**2 / (4 * np.pi * G)          # J/m^3 per (a0^2 / 4 pi G)
K_UNIT = E_UNIT * KPC**2                  # J/m  per (a0^2 kpc^2 / 4 pi G)
A0_KMS2_PER_KPC = A0 * KPC / KMS**2       # a0 in (km/s)^2/kpc  (~3493)
S_STAR = (SIGS / KMS)**2 / A0_KMS2_PER_KPC  # sigma*^2 / a0 in kpc (~17.6)


def Pi0(H=H0, lkh=LKH):
    return 0.5 * P_PL * lkh * 9 * H**2 / C**2


def ell_wall(K=KU, H=H0):
    return np.sqrt(K / Pi0(H))


def V_inf(K=KU, sig=SIGS):
    return np.sqrt(2 * G * K / (np.pi * sig**2))


def N_sort(K=KU, sig=SIGS):
    return sig**4 / (4 * np.pi * G * K)


def f_birth(sig=SIGS, lkh=LKH):
    return 3 * lkh * C**2 / (2 * sig**2)


# ---- rotor potential, reduced (a0 = 1) ----
def _s(p):
    return np.sqrt(1.0 - p)


def U1(p):
    s = _s(p)
    return p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)


def Vp(p):
    return 2 * p * (1 / _s(p) - 1)


def Vpp(p):
    s = _s(p)
    return 1 / s + 1 / s**3 - 2


def U1p(p):
    return p + Vp(p)


def U1pp(p):
    return 1 + Vpp(p)


def Ulam(p, lam):
    return lam * U1(p / lam) + (1 - lam) * p**2 / (2 * lam)


def Ulam_p(p, lam):
    return U1p(p / lam) + (1 - lam) * p / lam


def m_par(lam, q):
    """U_lam''(lam q) : longitudinal susceptibility^-1 of the common potential"""
    return (U1pp(q) + 1 - lam) / lam


def m_perp(lam, q):
    """U_lam'(lam q)/(lam q) : transverse one"""
    return (U1p(q) / q + 1 - lam) / lam
