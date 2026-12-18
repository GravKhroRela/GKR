"""Dossier 1221 - verifier V. Friction and pinning of domain walls.

Re-uses the validated constants, NFW halo, accretion history and the 1216 wall pressure F_wall from lib1220
(1220/V, cross-checked against 1216 to 1e-3 there).  Everything new is here.

Damped state field (model A + inertia), clock frame, per label k:
    (K_u/c^2)(u_tt + Gam_u u_t) - K_u lap u + d e/du = 0,   eta_u = K_u Gam_u / c^2  [energy*time/volume]
Natural damping time  tau_u = eta_u / PI0   (relaxation time of a mode of stiffness PI0, i.e. wavelength ~ l0)
    l0 = sqrt(K_u/PI0) = 349 kpc,  Gam_u = tau_u c^2 / l0^2.
Steady planar wall:  F = eta_u v int u'^2 dx   (exact);  spherical:  4 pi R^2 F = eta_u v int u'^2 4 pi r^2 dr.
"""
import sys
import numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1220/V")
from lib1220 import *          # noqa: F401,F403  (G, FOURPIG, A0, SIGS, C_KMS, PI0, KU, GYR, Ez, NFW, mah, F_wall, U1, V, ...)

L0 = np.sqrt(KU / PI0)          # kpc
KPC_PER_GYR_PER_KMS = 1.0227    # 1 km/s = 1.0227 kpc/Gyr
T_L0 = L0 / C_KMS * GYR         # light-crossing time of l0 in Gyr


def quintic(R, w, n=4000):
    """lam = 1 inside R, quintic step R -> R + w (same family as 1216/1220). returns r, u, u', lam, lam'."""
    t = (np.arange(n) + 0.5) / n
    r = R + w * t
    up = -30 * t**2 * (1 - t)**2 / w
    u = 1 - t**3 * (10 - 15 * t + 6 * t**2)
    lam = np.sin(np.pi * u / 2)**2
    lamp = (np.pi / 2) * np.sin(np.pi * u) * up
    return r, u, up, lam, lamp, w / n


def mobility_integrals(R, w):
    """I1 = int u'^2 dr (planar), I2 = int u'^2 r^2 dr / R_h^2 (spherical, normalised to R_h = R + w/2)."""
    r, u, up, lam, lamp, dr = quintic(R, w)
    Rh = R + w / 2
    return np.sum(up**2) * dr, np.sum(up**2 * r**2) * dr / Rh**2, Rh


def E_sel(lam, rho, q, z=0.0):
    """selection energy density relative to lam = 0 (article; reproduces birth/coex/return thresholds of lib1220)."""
    return lam * ((U1(q) + q**2 / 2) / FOURPIG - SIGS**2 * rho) + PI0 * Ez(z)**2 * lam / (1 + lam) - lam**2 * q**2 / (2 * FOURPIG)


def kink_I(rho, q, z=0.0, n=400):
    """I = int u'^2 dx of the static kink of the tilt-removed well e_s(u) = E(lam(u)) - lam(u) E(1) (>= 0 by concavity
    of E in lam? not always: clipped at 0).  I = int_0^1 sqrt(2 e_s/K_u) du ; tension gamma = K_u I."""
    u = (np.arange(n) + 0.5) / n
    lam = np.sin(np.pi * u / 2)**2
    E1 = E_sel(1.0, rho, q, z)
    es = np.clip(E_sel(lam, rho, q, z) - lam * E1, 0, None)
    return np.sum(np.sqrt(2 * es / KU)) / n
