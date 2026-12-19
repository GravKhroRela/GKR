"""Dossier 1239 - verifier V. Helpers (own implementation; constants re-used from lib1229/1230/1231).

Units: kpc, km/s, Msun. Pressures in Msun (km/s)^2/kpc^3 ; PI0 = 5.10e7 in these units.
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1231/V')
sys.path.insert(0, '/home/claude/gkr/dossier_1230/V')
sys.path.insert(0, '/home/claude/gkr/dossier_1229/V')
import numpy as np
from lib1231 import (G, FOURPIG, A0, SIGS, C_KMS, PI0, KU, FB, H0_KPC, RHOCRIT0, NFW, MW, REX, N_MW,
                     q_law, dV, V, U1, Mdot_F10, v_infall, dv_step, GYR)
from lib1230 import d2V

# physical constants (SI)
HBAR = 1.054571817e-34
H_PL = 6.62607015e-34
KB = 1.380649e-23
C_SI = 2.99792458e8
EV = 1.602176634e-19
MSUN = 1.98847e30
KPC_M = 3.0856775814913673e19
RHO_UNIT = MSUN / KPC_M**3                  # kg/m^3 per Msun/kpc^3
P_UNIT = MSUN * 1e6 / KPC_M**3              # J/m^3 per Msun (km/s)^2/kpc^3
ZETA32 = 2.6123753486854883
ZETA52 = 1.3414872572509171

Mb_MW = 6e10
VF_MW = (G * Mb_MW * A0)**0.25


def phi_nfw(H, r):
    """NFW potential with Phi(inf) = 0, (km/s)^2"""
    r = np.asarray(r, float)
    return -4 * np.pi * G * H.rhos * H.rs**3 * np.log1p(r / H.rs) / r


def bose_normal(m_eV, sigT_kms):
    """ideal Bose gas below T_c, kT = m sigT^2: normal (saturated) mass density and pressure.
    returns rho_n (Msun/kpc^3), P_T (Msun (km/s)^2/kpc^3), entropy density s_vol*T (same units as P)"""
    m = m_eV * EV / C_SI**2
    kT = m * (sigT_kms * 1e3)**2
    lamT = H_PL / np.sqrt(2 * np.pi * m * kT)
    nT = ZETA32 / lamT**3
    PT = ZETA52 * kT / lamT**3                    # J/m^3
    rho_n = m * nT / RHO_UNIT
    return rho_n, PT / P_UNIT, 2.5 * PT / P_UNIT
