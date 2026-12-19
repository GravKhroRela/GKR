"""Dossier 1229 - verifier V. Shared constants and rotor-law helpers (own implementation).

Units: kpc, km/s, Msun unless stated. Pressures/energy densities in Msun (km/s)^2 / kpc^3.
Rotor potential (article eq. U1): U1(p) = p^2/2 + V(p), V(p) = a0^2 (1-s)^3 (5/3 + s), s = sqrt(1 - p/a0).
Selection thresholds (article, annex 'Selection des phases'):
    birth       sig*^2 rho = PI0(z)   + [U1(q) + q^2/2]/4piG
    coexistence sig*^2 rho = PI0(z)/2 + U1(q)/4piG
    return      sig*^2 rho = PI0(z)/4 + V(q)/4piG
"""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6                       # kpc (km/s)^2 / Msun
FOURPIG = 4 * np.pi * G
KPC_M, MSUN = 3.0857e19, 1.98847e30
G_SI, C_SI = 6.674e-11, 2.99792458e8
UNIT_P = MSUN * 1e6 / KPC_M**3       # J/m^3 per Msun (km/s)^2/kpc^3
A0_SI = 1.132e-10
A0 = A0_SI * KPC_M / 1e6             # (km/s)^2 / kpc  (~3493)
SIGS = 248.0
C_KMS = C_SI / 1e3
ALPHA = 3e-6
LKH = ALPHA / (1 - 2 * ALPHA)
H0 = 67.4; h = H0 / 100
OM, OL, FB = 0.315, 0.685, 0.157
H0_SI = H0 * 1e3 / (KPC_M * 1e3)     # 1/s
H0_KPC = H0 / 1e3                    # km/s/kpc
KU_SI = 4e29                         # J/m
KU = KU_SI / (MSUN * 1e6 / KPC_M)    # Msun (km/s)^2 / kpc
RHOCRIT0 = 3 * H0_KPC**2 / (8 * np.pi * G)   # Msun/kpc^3


def Ez(z): return np.sqrt(OM * (1 + z)**3 + OL)


def PI0_SI(z=0.0):
    """expansion penalty Pi0 = (P/2) lam_kh 9 H^2/c^2, P = c^4/8piG  [J/m^3]"""
    P = C_SI**4 / (8 * np.pi * G_SI)
    return 0.5 * P * LKH * 9 * (H0_SI * Ez(z))**2 / C_SI**2


PI0 = PI0_SI(0.0) / UNIT_P
def Pi0(z=0.0): return PI0 * Ez(z)**2
def rhocrit(z=0.0): return RHOCRIT0 * Ez(z)**2


def s_of(p): return np.sqrt(np.clip(1 - np.asarray(p, float) / A0, 0.0, None))
def V(p):
    s = s_of(p); return A0**2 * (1 - s)**3 * (5 / 3 + s)
def dV(p):
    s = np.maximum(s_of(p), 1e-300); return 2 * np.asarray(p, float) * (1 / s - 1)
def U1(p): return 0.5 * np.asarray(p, float)**2 + V(p)


def q_law(gb):
    """charge field (= phantom field) for baryonic field gb: dV(q) = gb"""
    gb = float(gb)
    if gb <= 0: return 0.0
    return brentq(lambda q: dV(q) - gb, 0.0, A0 * (1 - 1e-15), xtol=1e-14, rtol=1e-14)
q_law_v = np.vectorize(q_law)


def rho_birth(q, z=0.0): return (Pi0(z) + (U1(q) + q**2 / 2) / FOURPIG) / SIGS**2
def rho_coex(q, z=0.0):  return (Pi0(z) / 2 + U1(q) / FOURPIG) / SIGS**2
def rho_ret(q, z=0.0):   return (Pi0(z) / 4 + V(q) / FOURPIG) / SIGS**2


def V_inf(): return np.sqrt(2 * G * KU / (np.pi * SIGS**2))


# ---- NFW halo, Dutton & Maccio 2014 c200(M, z) ----------------------------------------------------
def c_DM14(M200, z=0.0):
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * z**1.21)
    b = -0.101 + 0.026 * z
    return 10**(a + b * np.log10(M200 * h / 1e12))


class NFW:
    def __init__(self, M200, z=0.0, c=None):
        self.M200, self.z = M200, z
        self.c = c_DM14(M200, z) if c is None else c
        self.R200 = (3 * M200 / (4 * np.pi * 200 * rhocrit(z)))**(1 / 3)
        self.rs = self.R200 / self.c
        self.mc = np.log1p(self.c) - self.c / (1 + self.c)
        self.rhos = M200 / (4 * np.pi * self.rs**3 * self.mc)
        self.V200 = np.sqrt(G * M200 / self.R200)
    def rho(self, r):
        x = np.asarray(r, float) / self.rs; return self.rhos / (x * (1 + x)**2)
    def M(self, r):
        x = np.asarray(r, float) / self.rs
        return 4 * np.pi * self.rhos * self.rs**3 * (np.log1p(x) - x / (1 + x))
    def R_delta(self, delta):
        return brentq(lambda r: self.M(r) / (4 / 3 * np.pi * r**3) - delta * rhocrit(self.z), 1e-3 * self.rs, 50 * self.R200)
    def Vmax(self):
        x = np.linspace(0.5, 4, 4000) * self.rs
        return np.sqrt(G * self.M(x) / x).max()


def nfw_from_M500(M500, z=0.0):
    """NFW (Dutton-Maccio concentration) whose M500 equals the given value"""
    def f(lm):
        H = NFW(10**lm, z); R5 = H.R_delta(500); return H.M(R5) - M500
    lm = brentq(f, np.log10(M500) - 0.2, np.log10(M500) + 1.0, xtol=1e-8)
    return NFW(10**lm, z)
