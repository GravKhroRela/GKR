"""Dossier 1226 - verifier V. Independent minimal library (kpc, km/s, Msun).
Energy densities in Msun (km/s)^2/kpc^3; printed in units of Pi0 = 3.45105e-15 J/m^3.
Pseudo-spin: lam = sin^2(pi u/2), A = sin(pi u)/2, A^2 = lam(1-lam), n_z = 1-2 lam, |n_perp| = 2|A|.
"""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6                      # kpc (km/s)^2 / Msun
FOURPIG = 4 * np.pi * G
KPC_M = 3.0857e19
C_KMS = 299792.458
A0 = 1.132e-10 * KPC_M / 1e6        # (km/s)^2/kpc
SIGS = 248.0
J_M3 = 1.98847e30 * 1e6 / KPC_M**3  # 1 Msun (km/s)^2/kpc^3 in J/m^3
J_M = 1.98847e30 * 1e6 / KPC_M      # 1 Msun (km/s)^2/kpc in J/m
PI0 = 3.45105e-15 / J_M3
KU = 4e29 / J_M
ELL = np.sqrt(KU / PI0)             # 349 kpc
KAPPA = 0.1                         # kpc^2, cohesion (article, [A])
H0 = 67.4
RHOCRIT = 2.775e11 * (H0 / 100)**2 / 1e9   # Msun/kpc^3
RHOBAR = 0.262 * RHOCRIT
VINF = np.sqrt(2 * G * KU / (np.pi * SIGS**2))
GYR_PER_KMSKPC = 0.9778             # 1/(km/s/kpc) in Gyr

# Milky Way model as in 1216/1224 (Hernquist-like baryons, law up to r_ex, exhausted beyond)
MB, AB, REX = 6e10, 3.0, 180.0

def lam_of(u): return np.sin(np.pi * u / 2)**2
def A_of(u):   return np.sin(np.pi * u) / 2
def Pi(l):     return PI0 * l / (1 + l)
def dPi(l):    return PI0 / (1 + l)**2
def s_of(p):   return np.sqrt(np.clip(1 - p / A0, 1e-300, None))
def V(p):
    s = s_of(p); return A0**2 * (1 - s)**3 * (5 / 3 + s)
def dV(p):
    s = s_of(p); return 2 * p * (1 / s - 1)
def d2V(p):
    s = s_of(p); return 1 / s + 1 / s**3 - 2
def U1(p):     return 0.5 * p**2 + V(p)
def gb(r):     return G * MB / (np.asarray(r, float) + AB)**2
def q_law(g):  return brentq(lambda q: dV(q) - g, 0.0, A0 * (1 - 1e-15), xtol=1e-14, rtol=1e-13)
MC_EX = q_law(G * MB / (REX + AB)**2) * REX**2 / G   # charge enclosed at r_ex

def q_mw(r):
    """own field of the labelled charge: law inside r_ex, Keplerian outside."""
    r = np.atleast_1d(np.asarray(r, float))
    out = np.empty_like(r)
    for i, x in enumerate(r):
        out[i] = q_law(gb(x)) if x <= REX else G * MC_EX / x**2
    return out

def rho_mw(r, h=1e-3):
    """charge density from Gauss, rho = (1/4piG r^2) d(r^2 q)/dr (inside r_ex)."""
    r = np.asarray(r, float)
    f = lambda x: x**2 * q_mw(x)
    return (f(r * (1 + h)) - f(r * (1 - h))) / (2 * r * h) / (FOURPIG * r**2)

def sel_E(l, q, rho, j=0.0):
    """article selection energy relative to lam=0, plus a uniform pair-channel term -(j/2) A^2."""
    return Pi(l) - l * SIGS**2 * rho + l * U1(q) / FOURPIG + l * (1 - l) * q**2 / (2 * FOURPIG) - 0.5 * j * l * (1 - l)
