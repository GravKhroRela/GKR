"""Core functions for dossier 1101 verification (V). Units: kpc, km/s, Msun, Gyr."""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6            # kpc (km/s)^2 / Msun
A0 = 1.132e-10 * 3.0857e19 / 1e6   # (km/s)^2/kpc  (= 3493)
KPC_KMS_GYR = 0.9778       # 1 kpc/(km/s) in Gyr
MSUN_KPC3_GCM3 = 1.989e33 / (3.0857e21)**3   # 6.77e-32
RHO_CBAR = 0.1200 * 2.775e11 / 1e9  # mean cosmic charge density, Msun/kpc^3 (Planck18 Omega_c h^2)
SIG0 = 1.477e15            # sigma/m at 1 eV, cm^2/g (1096/1099)

def U1(p, a0=A0):
    s = np.sqrt(1 - p / a0)
    return p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)

def U1p_num(p, a0=A0, h=1e-6):
    return (U1(p + h * a0, a0) - U1(p - h * a0, a0)) / (2 * h * a0)

def Vp(q, a0=A0):
    """V'(q) = U1'(q) - q  (eq:coh)."""
    return 2 * q * ((1 - q / a0)**-0.5 - 1)

def Vpp(q, a0=A0):
    x = q / a0
    return 2 * ((1 - x)**-0.5 - 1) + x * (1 - x)**-1.5

def Vp_inv(gb, a0=A0):
    gb = np.atleast_1d(gb).astype(float)
    out = np.empty_like(gb)
    for i, g in enumerate(gb):
        out[i] = 0.0 if g <= 0 else (a0*(1-1e-15) if Vp(a0*(1-1e-15),a0) < g else brentq(lambda q: Vp(q, a0) - g, 0, a0 * (1 - 1e-15), xtol=1e-14 * a0))
    return out

def sigma_over_m(m_eV):
    return SIG0 * m_eV**5

def ell_kpc(rho_msun_kpc3, m_eV):
    """mean free path 1/(rho sigma/m), kpc"""
    return 1.0 / (rho_msun_kpc3 * MSUN_KPC3_GCM3 * sigma_over_m(m_eV)) / 3.0857e21

def plummer_M(r, M, a):
    return M * r**3 / (r**2 + a**2)**1.5

def law_profile(r, Mb_func):
    """isolated per-domain law: V'(p)=g_b ; returns p, M_c(<r), rho_c"""
    gb = G * Mb_func(r) / r**2
    p = Vp_inv(gb)
    Mc = r**2 * p / G
    rho = np.gradient(Mc, r) / (4 * np.pi * r**2)
    return gb, p, Mc, rho
