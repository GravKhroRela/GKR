"""Dossier 1110 - verifier V. Shared tools: cosmology (from 1107/V), mass histories, phase tests."""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1107/V"); sys.path.insert(0, "/home/claude/gkr/dossier_1103/V"); sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
import core
from cosmo import (H0, h, OM, OL, KMS_KPC_GYR, RHOCRIT0, K_U, K1, E2, lookback, z_of_lookback, age0,
                   thr_coex, thr_birth, rhobar, Dpen, c_DM14, nfw_at, edge, make, vmax, vinf)
from core import G, SIGS, Obj
from prof import GNFW

A0 = 1.2e-10 * 3.08568e19 / 1e6          # a0 = 1.2e-10 m/s^2 in (km/s)^2/kpc = 3703
core.A0 = A0                              # use the same a0 in the cost U1 (negligible for dwarfs)
GYR = 0.9778                              # 1 kpc/(km/s) in Gyr

def Vp(p):
    """calV'(p) = 2p[(1-p/a0)^(-1/2) - 1], capped below a0."""
    p = np.clip(p, 0, 0.999 * A0)
    return 2 * p * (1 / np.sqrt(1 - p / A0) - 1)

def Vp_inv(g):
    return brentq(lambda p: Vp(p) - g, 0, 0.999 * A0) if g > 0 else 0.0

def age(z):
    return age0() - lookback(z)

# ---------- mass histories ----------
def hist_fakhouri(M0, z0=0.0, zmax=15.0):
    """Fakhouri, Ma & Boylan-Kolchin 2010 mean rate: dM/dt = 46.1 Msun/yr (M/1e12)^1.1 (1+1.11z) E(z).
    Integrated backwards from M(z0)=M0. Returns callable M(z)."""
    H0g = H0 * KMS_KPC_GYR / 1000.0      # 1/Gyr
    def dMdz(z, lM):
        M = np.exp(lM[0])
        dMdt = 46.1e9 * (M / 1e12)**1.1 * (1 + 1.11 * z) * np.sqrt(E2(z))   # Msun/Gyr
        dtdz = -1.0 / ((1 + z) * H0g * np.sqrt(E2(z)))
        return [dMdt * dtdz / M]
    zs = np.linspace(z0, zmax, 600)
    s = solve_ivp(dMdz, (z0, zmax), [np.log(M0)], t_eval=zs, rtol=1e-8, atol=1e-10)
    lM = s.y[0]
    return lambda z: np.exp(np.interp(z, zs, lM))

def hist_wechsler(M0, z0=0.0):
    """Wechsler et al. 2002: M(a) = M0 exp[-2 a_c (a0/a - 1)], a_c = 4.1/c_vir (c_vir ~ 1.25 c200 at z=0)."""
    c = c_DM14(M0, z0) * 1.25
    ac = 4.1 / c / (1 + z0)
    a0 = 1 / (1 + z0)
    return lambda z: M0 * np.exp(-2 * ac / a0 * (a0 * (1 + z) - 1) * 1.0)

def M200_of_Vmax(V, z=0.0):
    return 10**brentq(lambda l: vmax(nfw_at(10**l, z)[0]) - V, 6, 14, xtol=1e-6)

def Ksp_nfw(M, z, n=400):
    p, r200, c = nfw_at(M, z)
    R = edge(p, z)
    return make(p, R, z, n).K_spont(), p, r200, c, R
