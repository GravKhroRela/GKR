"""Dossier 1223 - verifier V. Minimal independent constants and functions (kpc, km/s, Msun).
Energy densities in Msun (km/s)^2/kpc^3; converted to Pi0 = 3.45105e-15 J/m^3 when printed.
Cross-checked against 1216 values (Pi0, K_u, a0, sigma*, N, r_ex) in v0 of each script.
"""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6                                   # kpc (km/s)^2 / Msun
FOURPIG = 4 * np.pi * G
KPC = 3.0857e19                                  # m
A0 = 1.132e-10 * KPC / 1e6                       # (km/s)^2/kpc
SIGS = 248.0                                     # km/s
J_M3 = 1.98847e30 * 1e6 / KPC**3                 # J/m^3 per Msun (km/s)^2/kpc^3
J_M = 1.98847e30 * 1e6 / KPC                     # J/m   per Msun (km/s)^2/kpc
PI0 = 3.45105e-15 / J_M3
KU = 4e29 / J_M
ELL = np.sqrt(KU / PI0)                          # 349 kpc
KAPPA = 0.1                                      # kpc^2 (article, cohesion)
H0 = 67.4
RHOBAR = 0.262 * 2.775e11 * (H0 / 100)**2 / 1e9  # Msun/kpc^3 (1220 convention)
MB, AB = 6e10, 3.0                               # MW Hernquist baryons (1216)
REX = 180.0
VINF = np.sqrt(2 * G * KU / (np.pi * SIGS**2))   # Hardy threshold velocity (article formula)

def Pi(l):  return PI0 * l / (1 + l)
def dPi(l): return PI0 / (1 + l)**2
def s_of(p): return np.sqrt(np.clip(1 - p / A0, 1e-300, None))
def V(p):
    s = s_of(p); return A0**2 * (1 - s)**3 * (5 / 3 + s)
def dV(p):
    s = s_of(p); return 2 * p * (1 / s - 1)
def d2V(p):
    s = s_of(p); return 1 / s + 1 / s**3 - 2
def U1(p): return 0.5 * p**2 + V(p)
def gb(r): return G * MB / (np.asarray(r, float) + AB)**2

def U_lam_of_X(lam, p):
    """Rotor potential at activity lam as a function of |X| = p (field units), article eq. (t from q = a0 t(2-t), p = lam q)."""
    q = p / lam
    t = 1 - np.sqrt(np.clip(1 - q / A0, 0, None))
    return lam * A0**2 * (4 / 3 * t**2 * (3 - t) - lam / 2 * t**2 * (2 - t)**2)

def q_law(g):
    return brentq(lambda q: dV(q) - g, 0.0, A0 * (1 - 1e-15), xtol=1e-14, rtol=1e-13)

def law_profile(r):
    q = np.array([q_law(x) for x in gb(r)])
    M = q * r**2 / G
    rho = np.gradient(M, r) / (4 * np.pi * r**2)
    return q, M, rho

N_MW = None
def n_mw():
    rr = np.array([REX * (1 - 1e-6), REX])
    q = q_law(gb(REX)); return q * REX**2 / G
