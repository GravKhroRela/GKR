"""Dossier 1268, verificateur V : bibliotheque commune (ecrite par V).

Unites : kpc, km/s, Msun, G = 4.30091e-6 kpc (km/s)^2/Msun, sauf mention SI.
Loi (equation d'equilibre de la charge condensee) : V'(q) = g_N,
V'(p) = 2p[(1-p/a0)^(-1/2) - 1], parametree par q = a0 t(2-t), g_N = 2 a0 t^2 (2-t)/(1-t).
Potentiel V(p) = a0^2 (1-s)^3 (5/3 + s), s = sqrt(1-p/a0).
Gaz de Bose ideal non relativiste : lambda_T = h/(m s_T sqrt(2 pi)), s_T^2 = kT/m.
Fonctions reprises (meme recette) de 1265/V/lib1265.py, recopiees ici pour ne rien ecrire ailleurs.
"""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6
A0 = 3493.0                      # (km/s)^2/kpc = 1.132e-10 m/s^2
C_KMS = 299792.458
ZETA32, ZETA52 = 2.612375349, 1.341487257
H_SI = 6.62607015e-34
HBAR_SI = 1.054571817e-34
EVKG = 1.78266192e-36
MSUN = 1.98892e30
KPC = 3.0856776e19
MSUN_KPC3 = MSUN / KPC ** 3
G_SI = 6.674e-11
GYR = 3.15576e16
KPC_PER_KMS_GYR = 1.0227          # 1 km/s * 1 Gyr = 1.0227 kpc


def Vf(Mb):
    return (G * Mb * A0) ** 0.25


def Vpot(p):
    s = np.sqrt(1 - p / A0)
    return A0 ** 2 * (1 - s) ** 3 * (5.0 / 3.0 + s)


def Vprime(p):
    return 2 * p * ((1 - p / A0) ** -0.5 - 1)


def q_of_gN(gN):
    gN = np.atleast_1d(np.asarray(gN, float))
    out = np.zeros_like(gN)
    for i, g in enumerate(gN):
        if g <= 0:
            continue
        f = lambda t: 2 * A0 * t * t * (2 - t) / (1 - t) - g
        t = brentq(f, 1e-16, 1 - 1e-15, xtol=1e-18, rtol=1e-14)
        out[i] = A0 * t * (2 - t)
    return out


def law_point(Mb, r):
    """Baryons ponctuels : q(r), rho_loi (Msun/kpc^3), M_c(<r), V_c(r)."""
    r = np.atleast_1d(np.asarray(r, float))
    gb = G * Mb / r ** 2
    q = q_of_gN(gb)
    Mc = q * r ** 2 / G
    eps = 1e-4
    qp = q_of_gN(G * Mb / (r * (1 + eps)) ** 2)
    qm = q_of_gN(G * Mb / (r * (1 - eps)) ** 2)
    s = (np.log(qp) - np.log(qm)) / (np.log(1 + eps) - np.log(1 - eps))
    rho = q / (4 * np.pi * G * r) * (2 + s)
    Vc = np.sqrt((gb + q) * r)
    return q, rho, Mc, Vc


def rho_sat(s_kms, m_ev):
    """Densite massique saturee m zeta(3/2)/lambda_T^3, Msun/kpc^3."""
    m = m_ev * EVKG
    lam = H_SI / (m * s_kms * 1e3 * np.sqrt(2 * np.pi))
    return ZETA32 * m / lam ** 3 / MSUN_KPC3


def r_frontier(Mb, m_ev, s_kms, rmin=0.1, rmax=1e5):
    rs = rho_sat(s_kms, m_ev)
    f = lambda lr: np.log(law_point(Mb, np.exp(lr))[1][0] / rs)
    a, b = np.log(rmin), np.log(rmax)
    if f(b) > 0:
        return np.inf
    if f(a) < 0:
        return 0.0
    return np.exp(brentq(f, a, b, xtol=1e-9))


def polylog(s, z, nmax=4000):
    k = np.arange(1, nmax + 1)
    return np.sum(z ** k / k ** s)
