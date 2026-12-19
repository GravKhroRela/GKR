"""Dossier 1231 - verifier V. Flame-front helpers (own implementation; constants and wall balance from lib1229/lib1230).

Units: kpc, km/s, Msun. Pressures in Msun (km/s)^2/kpc^3; PI0 = 5.10e7 in these units.
Flame push of a stationary flux of charge crossing a static wall (latent-heat step -sig*^2 lam, L1 reading):
    P = sig*^2 int rho |lam'| dr = jump of the momentum flux = (Mdot/4piR^2) * (sqrt(v^2 + 2 sig*^2) - v)   (thin wall, one way)
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1230/V')
sys.path.insert(0, '/home/claude/gkr/dossier_1229/V')
import numpy as np
from lib1230 import (G, FOURPIG, A0, SIGS, C_KMS, PI0, KU, FB, H0_KPC, RHOCRIT0, NFW, c_DM14, V_inf,
                     MW, REX, N_MW, wall_balance, q_law, dV, V, U1)

GYR = 1.0227          # 1 Gyr in kpc/(km/s)


def Fv(v, s=SIGS):
    """momentum per unit mass given to the wall by one crossing at wall-frame speed v: sqrt(v^2+2s^2) - v, times v (flux factor)"""
    v = np.asarray(v, float)
    return v * (np.sqrt(v**2 + 2 * s**2) - v)


def dv_step(v, s=SIGS):
    v = np.asarray(v, float)
    return np.sqrt(v**2 + 2 * s**2) - v


def Mdot_F10(M200, kind="mean", z=0.0):
    """Fakhouri, Ma & Boylan-Kolchin 2010, eq. 2 (total mass growth rate, Msun/Gyr)"""
    A, b = (46.1e9, 1.11) if kind == "mean" else (25.3e9, 1.65)
    OM, OL = 0.315, 0.685
    return A * (M200 / 1e12)**1.1 * (1 + b * z) * np.sqrt(OM * (1 + z)**3 + OL)


def push_flux(Mdot_c_gyr, R, v, ways=1):
    """flame push (Msun (km/s)^2/kpc^3) at a thin wall of radius R, charge mass flux Mdot_c (Msun/Gyr), infall speed v"""
    j = Mdot_c_gyr / GYR / (4 * np.pi * R**2)
    return ways * j * dv_step(v)


def v_infall(halo, r, r_ta=1000.0):
    """radial speed of a stream falling from rest at r_ta in the NFW potential (extrapolated), km/s"""
    def Phi(x):
        xx = np.asarray(x, float) / halo.rs
        return -4 * np.pi * G * halo.rhos * halo.rs**3 * np.log1p(xx) / np.asarray(x, float)
    return np.sqrt(np.maximum(2 * (Phi(r_ta) - Phi(r)), 0.0))


def deficit_grid(r0s, ws):
    """v27 wall deficit F = Pi(lam_c) + B + C - J_c (PI0 units) on the 1216/1230 family (lam=1 then C^2 step)"""
    rows = []
    for r0 in r0s:
        for w in ws:
            d = wall_balance(r0, w, lambda r: 0.0 * r)
            rows.append((r0, w, d['Rh'], d['F'] / PI0 + 0.5, d['B'] / PI0, d['C'] / PI0, d['Jc'] / PI0))
    return np.array(rows)
