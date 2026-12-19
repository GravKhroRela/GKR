"""Dossier 1236 - verifier V. Shared constants and rotor helpers (own implementation).

SI units unless stated. Rotor potential in reduced units (article eq. U1), p = 4 pi G |X| (an acceleration):
    U1(p) = p^2/2 + V(p),  V(p) = a0^2 (1-s)^3 (5/3 + s),  s = sqrt(1 - p/a0)
    U_lam(lam q) = lam U1(q) + lam (1-lam) q^2 / 2          (article)
Working action of 1235 (to be examined here):
    L_rot = -(c_k lam / 2) g^{mu nu} h_ab nabla_mu X^a nabla_nu X^b - U_u(|X|) - P_v.g_T + mu_vac(-D.P_v)
            + varpi_rho [rho - rhobar - Lap phi_c],   X = P_v + lam P_c,  c_k = 4 pi G kappa.
"""
import numpy as np

HBAR = 1.054571817e-34
C = 2.99792458e8
G = 6.6743e-11
FOURPIG = 4 * np.pi * G
KPC = 3.0857e19
PC = KPC / 1e3
MSUN = 1.98892e30
YR = 3.15576e7
GYR = 1e9 * YR

A0 = 1.132e-10
B = 6 * A0
EPS_L = B**2 / (4 * np.pi * G)
KU = 4.0e29
SIGS = 248e3
KAPPA = 0.1 * KPC**2
CK = FOURPIG * KAPPA                      # cohesion coefficient 4 pi G kappa  [m^5 kg^-1 s^-2]
PI0 = 3.45e-15
ALPHA = 3e-6
LKH = ALPHA / (1 - 2 * ALPHA)
GAMMA = 1e-7
H0 = 67.4e3 / (1e3 * KPC)
MSUN_KPC3 = MSUN / KPC**3


def s_of(p):
    return np.sqrt(np.clip(1 - np.asarray(p, float) / A0, 1e-300, None))


def Vr(p):
    """nonlinear part of the reduced rotor potential, V = U1 - p^2/2"""
    s = s_of(p)
    return A0**2 * (1 - s)**3 * (5 / 3 + s)


def dV(p):
    s = s_of(p)
    return 2 * np.asarray(p, float) * (1 / s - 1)


def d2V(p):
    s = s_of(p)
    return 1 / s + 1 / s**3 - 2


def U1(p):
    return 0.5 * np.asarray(p, float)**2 + Vr(p)


def U1_article(p):
    s = s_of(p)
    p = np.asarray(p, float)
    return p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)


def Ulam(p, lam):
    """reduced potential at activity lam as a function of p = 4 pi G |X|:  U_lam(p) = lam U1(p/lam) + (1-lam) p^2/(2 lam)"""
    return lam * U1(p / lam) + (1 - lam) * p**2 / (2 * lam)


def q_law(gb):
    from scipy.optimize import brentq
    if gb <= 0:
        return 0.0
    return brentq(lambda q: dV(q) - gb, 0.0, A0 * (1 - 1e-15), xtol=1e-30, rtol=1e-14)


def lam_of_u(u):
    return np.sin(np.pi * u / 2)**2


def dlam_du(u):
    return 0.5 * np.pi * np.sin(np.pi * u)


def rotor_gap():
    """transverse rotor gap at zero field for the covariant cohesion (inertia J_b = kappa): omega_r = c / sqrt(kappa)"""
    return C / np.sqrt(KAPPA)


def cs2(rho, lam=1.0):
    """cohesion sound speed squared c_s^2 = 4 pi G kappa lam^3 rho (article: 4 pi G kappa rho at lam = 1)"""
    return CK * lam**3 * rho
