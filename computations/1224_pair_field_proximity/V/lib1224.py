"""Dossier 1224 - verifier V. Independent minimal library (kpc, km/s, Msun).
Energy densities in Msun (km/s)^2/kpc^3, printed in units of Pi0 = 3.45105e-15 J/m^3.
Pair amplitude A = sin(pi u)/2, |A| = sqrt(lam(1-lam)), lam = sin^2(pi u/2).
"""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6
FOURPIG = 4 * np.pi * G
KPC = 3.0857e19
A0 = 1.132e-10 * KPC / 1e6
SIGS = 248.0
J_M3 = 1.98847e30 * 1e6 / KPC**3
J_M = 1.98847e30 * 1e6 / KPC
PI0 = 3.45105e-15 / J_M3
KU = 4e29 / J_M
ELL = np.sqrt(KU / PI0)                      # 349 kpc
H0 = 67.4
RHOBAR = 0.262 * 2.775e11 * (H0 / 100)**2 / 1e9
MB, AB, REX = 6e10, 3.0, 180.0
VINF = np.sqrt(2 * G * KU / (np.pi * SIGS**2))

def lam_of(u): return np.sin(np.pi * u / 2)**2
def A_of(u):   return np.sin(np.pi * u) / 2
def Pi(l):     return PI0 * l / (1 + l)
def s_of(p):   return np.sqrt(np.clip(1 - p / A0, 1e-300, None))
def V(p):
    s = s_of(p); return A0**2 * (1 - s)**3 * (5 / 3 + s)
def dV(p):
    s = s_of(p); return 2 * p * (1 / s - 1)
def U1(p):     return 0.5 * p**2 + V(p)
def gb(r):     return G * MB / (np.asarray(r, float) + AB)**2
def q_law(g):  return brentq(lambda q: dV(q) - g, 0.0, A0 * (1 - 1e-15), xtol=1e-14, rtol=1e-13)
def N_mw():    return q_law(gb(REX)) * REX**2 / G

def sel_energy(l, q, rho):
    """1216 selection energy relative to lam = 0 (written from the article's E(lam))."""
    return Pi(l) - l * SIGS**2 * rho + (l * (U1(q) + q**2 / 2) - l**2 * q**2 / 2) / FOURPIG

def step_u(r, r0, w):
    """1216 family: u = 1 for r < r0, C^2 quintic step to 0 over width w."""
    t = np.clip((r - r0) / w, 0, 1)
    s = t**3 * (10 - 15 * t + 6 * t**2)
    return 1 - s

def yukawa_conv(f, r, L):
    """3D convolution of spherically symmetric f(r) with unit-integral Yukawa kernel e^{-d/L}/(4 pi L^2 d).
    Exact angular integral: K(r,r') = (e^{-|r-r'|/L} - e^{-(r+r')/L}) / (2 L r r')."""
    dr = np.gradient(r)
    R, Rp = np.meshgrid(r, r, indexing='ij')
    K = (np.exp(-np.abs(R - Rp) / L) - np.exp(-(R + Rp) / L)) / (2 * L * R * Rp)
    return K @ (f * Rp[0]**2 * dr)
