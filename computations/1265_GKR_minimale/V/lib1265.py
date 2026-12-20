"""Dossier 1265, verificateur V : bibliotheque commune.

Unites : kpc, km/s, Msun (G = 4.30091e-6 kpc (km/s)^2 / Msun), sauf mention SI.
Loi (v27) : V'(q) = g_b, V'(p) = 2p[(1-p/a0)^(-1/2) - 1] ; parametre q = a0 t(2-t),
g_b = 2 a0 t^2 (2-t)/(1-t).  Densite de la loi (sphere) rho = (1/4piG r^2) d(r^2 q)/dr.
Degenerescence D = rho lambda_T^3 / m, lambda_T = h / (m s sqrt(2 pi)), s^2 = kT/m.
"""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6           # kpc (km/s)^2 / Msun
A0 = 3493.0              # (km/s)^2 / kpc  (= 1.132e-10 m/s^2)
ZETA32 = 2.6124
ZETA52 = 1.3415
H_SI = 6.62607015e-34
EVKG = 1.78266192e-36    # kg per eV/c^2
MSUN = 1.98892e30
KPC = 3.0856776e19
MSUN_KPC3 = MSUN / KPC ** 3          # kg/m^3 per Msun/kpc^3
G_SI = 6.674e-11
H0 = 67.4                # km/s/Mpc
h = H0 / 100.0
RHO_CRIT = 3 * (H0 / 1e3) ** 2 / (8 * np.pi * G)   # Msun/kpc^3  (H0 en km/s/kpc)
OM, OC = 0.315, 0.264
RHO_M = OM * RHO_CRIT
PI0_SI = 3.45e-15        # J/m^3 (CONTEXTE)
SST = 248.0              # sigma_* km/s (v27)


def Vf(Mb):
    """Vitesse asymptotique (G Mb a0)^(1/4), km/s."""
    return (G * Mb * A0) ** 0.25


def q_of_gb(gb):
    gb = np.atleast_1d(np.asarray(gb, float))
    out = np.zeros_like(gb)
    for i, g in enumerate(gb):
        if g <= 0:
            continue
        f = lambda t: 2 * A0 * t * t * (2 - t) / (1 - t) - g
        t = brentq(f, 1e-16, 1 - 1e-15, xtol=1e-18, rtol=1e-14)
        out[i] = A0 * t * (2 - t)
    return out


def law_point(Mb, r):
    """Baryons ponctuels : q(r), rho_law(r) (Msun/kpc^3), M_c(<r), V_c(r)."""
    r = np.atleast_1d(np.asarray(r, float))
    gb = G * Mb / r ** 2
    q = q_of_gb(gb)
    Mc = q * r ** 2 / G
    # derivee logarithmique numerique
    eps = 1e-4
    qp = q_of_gb(G * Mb / (r * (1 + eps)) ** 2)
    qm = q_of_gb(G * Mb / (r * (1 - eps)) ** 2)
    s = (np.log(qp) - np.log(qm)) / (np.log(1 + eps) - np.log(1 - eps))
    rho = q / (4 * np.pi * G * r) * (2 + s)
    Vc = np.sqrt((gb + q) * r)
    return q, rho, Mc, Vc


def degeneracy(rho, s_kms, m_ev):
    """rho en Msun/kpc^3, s = sqrt(kT/m) en km/s."""
    m = m_ev * EVKG
    lam = H_SI / (m * s_kms * 1e3 * np.sqrt(2 * np.pi))
    return rho * MSUN_KPC3 / m * lam ** 3


def rho_sat(s_kms, m_ev):
    """Densite de saturation (normale) m * 2.612 / lambda_T^3 en Msun/kpc^3."""
    m = m_ev * EVKG
    lam = H_SI / (m * s_kms * 1e3 * np.sqrt(2 * np.pi))
    return ZETA32 * m / lam ** 3 / MSUN_KPC3


def r_frontier(Mb, m_ev, s_kms, rmin=1.0, rmax=1e5):
    """Rayon ou rho_law(r) = rho_sat(s) (frontiere de coherence), kpc ; nan si au-dela de rmax."""
    rs = rho_sat(s_kms, m_ev)
    f = lambda lr: np.log(law_point(Mb, np.exp(lr))[1][0] / rs)
    a, b = np.log(rmin), np.log(rmax)
    if f(b) > 0:
        return np.inf
    if f(a) < 0:
        return 0.0
    return np.exp(brentq(f, a, b, xtol=1e-8))


# ---------- halos herites (relations de memoire, non verifiees) ----------
def moster_mstar(M200):
    """Moster et al. 2013, z = 0 (de memoire) : M*/M200."""
    N, M1, b, g = 0.0351, 10 ** 11.59, 1.376, 0.608
    return M200 * 2 * N / ((M200 / M1) ** (-b) + (M200 / M1) ** g)


def M200_of_Mstar(Ms):
    f = lambda lm: np.log(moster_mstar(10 ** lm) / Ms)
    return 10 ** brentq(f, 8.0, 16.5)


def conc(M200):
    """Dutton & Maccio 2014, NFW 200c, z = 0 (de memoire)."""
    return 10 ** (0.905 - 0.101 * np.log10(M200 * h / 1e12))


def r200(M200):
    return (3 * M200 / (4 * np.pi * 200 * RHO_CRIT)) ** (1 / 3)


def mu(x):
    return np.log(1 + x) - x / (1 + x)


def nfw_M(M200, r):
    c = conc(M200)
    rs = r200(M200) / c
    return M200 * mu(r / rs) / mu(c)


def nfw_rho(M200, r):
    c = conc(M200)
    R = r200(M200)
    rs = R / c
    rho_s = M200 / (4 * np.pi * rs ** 3 * mu(c))
    x = r / rs
    return rho_s / (x * (1 + x) ** 2)


def V200(M200):
    return np.sqrt(G * M200 / r200(M200))


def Vmax_nfw(M200):
    c = conc(M200)
    xm = 2.163
    return V200(M200) * np.sqrt(mu(xm) / mu(c) * c / xm)
