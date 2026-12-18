"""Dossier 1218 - verifier V. Constants and helpers (independent of 1216 code; values cross-checked).

Clock (khronon) sector in quasi-static weak field, spherical symmetry.
  T = t + xi(x)  ->  n_i = -d_i xi (tilt), K = K0 + dK,  dK = -Lap(xi)  (c = 1),  K0 = 3H/c.
  Static energy density (article sign convention, Lkh + penalty of L_sel):
      e = (P/2) lam_kh [ (K0+dK)^2 + lam * (W[K0+dK])^2 ]      (W = smoothing on ell_Psi)
  The linear term 2 K0 dK is a total divergence: int dK dV = -(flux of tilt at the boundary)  (Gauss).
"""
import numpy as np

# --- SI ---
c = 2.99792458e8
Gsi = 6.674e-11
kpc = 3.0857e19
Mpc = 1e3 * kpc
H0 = 67.4e3 / Mpc
P = c**4 / (8 * np.pi * Gsi)               # (P/2) R = c^4 R / 16 pi G
ALPHA = 3e-6
LKH = ALPHA / (1 - 2 * ALPHA)
K0 = 3 * H0 / c
PI0 = 0.5 * P * LKH * K0**2                # J/m^3
GAMMA = 1e-7
SIGS = 248e3                               # m/s
A0 = 1.132e-10

# --- galactic units (kpc, km/s, Msun) ---
G = 4.30091e-6
J_PER_M3 = 1.98847e30 * 1e6 / kpc**3
J_PER_M = 1.98847e30 * 1e6 / kpc
PI0_gal = PI0 / J_PER_M3                   # Msun (km/s)^2 / kpc^3
KU = 4e29 / J_PER_M
MB, AB = 6e10, 3.0                         # Hernquist MW baryons
NLAB = 1.214e12                            # labelled inventory N = M_law(180 kpc) (1216)
REX = 180.0
RHOBAR = 0.315 * 2.775e11 * 0.674**2 / 1e9  # Msun/kpc^3 (Omega_m)
RHOBAR_C = 0.26 * 2.775e11 * 0.674**2 / 1e9 # charge mean density (Omega_c ~ 0.26)


def Pi(l, a=0.0):
    """relaxed penalty, with global clock compression a = A/K0 (A = Lagrange multiplier of int dK dV)."""
    return (1 + a)**2 * l / (1 + l)        # units of Pi0


def gb(r):                                 # (km/s)^2/kpc
    return G * MB / (r + AB)**2


def g_si(g_gal):                           # (km/s)^2/kpc -> m/s^2
    return g_gal * 1e6 / kpc


def step(r, r0, w):
    """1216 family: u = 1 - s((r-r0)/w), s = t^3(10-15t+6t^2); lam = sin^2(pi u/2)."""
    t = np.clip((r - r0) / w, 0, 1)
    s = t**3 * (10 - 15 * t + 6 * t**2)
    sp = 30 * t**2 * (1 - t)**2 / w
    u = 1 - s
    lam = np.sin(np.pi * u / 2)**2
    lamp = -(np.pi / 2) * np.sin(np.pi * u) * sp
    return lam, u, -sp, lamp


def radial_gauss_matrix(r, dr, ell):
    """3D Gaussian smoothing (std ell) acting on radial functions: (Wf)_i = sum_j W_ij f_j."""
    R, Rp = np.meshgrid(r, r, indexing="ij")
    K = (Rp / R) / (np.sqrt(2 * np.pi) * ell) * (np.exp(-(R - Rp)**2 / (2 * ell**2)) - np.exp(-(R + Rp)**2 / (2 * ell**2)))
    W = K * dr[None, :]
    return W / W.sum(axis=1, keepdims=True)
