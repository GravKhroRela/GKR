"""Dossier 1100 - verifier V - core definitions (independent code).
Units: kpc, km/s, Msun. G in kpc (km/s)^2 / Msun. Fields in (km/s)^2/kpc.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import k1

G = 4.30091e-6
KPC_M = 3.0857e19
A0_SI = 1.132e-10                      # m/s^2, article (cH_L/sqrt 24)
A0 = A0_SI * KPC_M / 1e6               # (km/s)^2/kpc  ~ 3493
MYR_S = 3.156e13
KMS_KPC_TO_MYR = KPC_M / 1e3 / MYR_S   # kpc/(km/s) in Myr  ~ 977.8

DATA = "/home/claude/depot_gkr/data/astro/dsph_847.csv"


def load():
    rows = []
    with open(DATA) as f:
        lines = [l for l in f if not l.startswith('#')]
    hdr = lines[0].strip().split(',')
    for l in lines[1:]:
        if not l.strip():
            continue
        v = l.strip().split(',')
        d = {h: (v[i] if i == 0 else float(v[i])) for i, h in enumerate(hdr)}
        rows.append(d)
    return rows


# ---- constitutive functions (article eq U1, eq coh) ----
def U1(p):
    s = np.sqrt(1 - p / A0)
    return p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)


def Vp(q):
    """V'(q) = U1'(q) - q = 2q[(1-q/a0)^-1/2 - 1]"""
    return 2 * q * ((1 - q / A0)**-0.5 - 1)


def Vpp(q):
    x = 1 - q / A0
    return 2 * (x**-0.5 - 1) + q / A0 * x**-1.5


def Vp_inv(g):
    if g <= 0:
        return 0.0
    return brentq(lambda q: Vp(q) - g, 0, A0 * (1 - 1e-15), xtol=1e-14 * A0, maxiter=500)


# ---- Plummer stars ----
def Mplum(r, M, a):
    return M * r**3 / (r * r + a * a)**1.5


def gplum(r, M, a):
    return G * M * r / (r * r + a * a)**1.5


def plummer_hat(k, M, a):
    """Fourier transform of Plummer density, rho_hat(0) = M"""
    x = np.maximum(k * a, 1e-300)
    return M * x * k1(x)


def sigma_from_g(g, r):
    return np.sqrt(g * r / 3.0)
