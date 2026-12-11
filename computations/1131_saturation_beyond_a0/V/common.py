"""Dossier 1131, verifier V: shared constants and functions (units kpc, Msun, km/s).

Conventions follow the verifier code of dossier 1124 (z = 0, h = 0.7,
Omega_c = 0.26, Omega_m = 0.31, charge = FC * NFW, Dutton & Maccio 2014 c200).
"""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6            # kpc (km/s)^2 / Msun
A0 = 1.132e-10 * 3.0857e19 / 1e6   # (km/s)^2 / kpc  (= 3493)
SIG = 248.0               # sigma_* km/s
KU = 6.1e12               # Msun (km/s)^2 / kpc  (4e29 J/m)
KAPPA = 0.1               # kpc^2
h = 0.7
RHO_CRIT = 277.536627 * h**2       # Msun/kpc^3
OM_C, OM_M = 0.26, 0.31
FC = OM_C / OM_M
RHOBAR_C = OM_C * RHO_CRIT
PEN = {'birth': 25.1, 'coex': 12.6, 'return': 6.3}
U1A0 = 13.0 / 6.0 * A0**2          # U1(a0)  (x 4 pi G)
RHO_SAT = U1A0 / (4 * np.pi * G * SIG**2)   # = 13 a0^2 / (24 pi G sigma*^2)


def U1(p):
    """4 pi G U_1(p); +inf beyond a0 (v26.2)."""
    p = np.asarray(p, float)
    s = np.sqrt(np.clip(1.0 - p / A0, 0, None))
    return np.where(p <= A0, p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5), np.inf)


def U1S(q):
    """Saturated cost U_1(min(q, a0)) (proposal S)."""
    return U1(np.minimum(np.asarray(q, float), A0))


def U1p(p):
    """dU1/dp (support acceleration), diverges as 2 a0 / s at p -> a0."""
    p = np.asarray(p, float)
    s = np.sqrt(np.clip(1.0 - p / A0, 1e-300, None))
    f = 4 * (2 + s) / (3 * (1 + s)**2) - 0.5
    fs = 4.0 / 3.0 * (-3 - s) / (1 + s)**3
    return 2 * p * f + p**2 * fs * (-1.0 / (2 * A0 * s))


def law_g_from_gN(gN):
    """Exact v26 law: gN = 2B(y - D), g = B(2y - D), D = y(sqrt(1+9y^2) - 3y), B = 6 a0."""
    B = 6 * A0
    gN = np.atleast_1d(np.asarray(gN, float))
    out = np.zeros_like(gN)
    for i, x in enumerate(gN):
        if x <= 0:
            continue
        f = lambda y: 2 * B * (y - y * (np.sqrt(1 + 9 * y * y) - 3 * y)) - x
        y = brentq(f, 0, 1e8)
        D = y * (np.sqrt(1 + 9 * y * y) - 3 * y)
        out[i] = B * (2 * y - D)
    return out


def c200_DM14(M200):
    return 10**(0.905 - 0.101 * np.log10(M200 * h / 1e12))


def mu(x):
    return np.log1p(x) - x / (1 + x)


class NFW:
    def __init__(self, M200, c=None):
        self.M200 = M200
        self.c = c200_DM14(M200) if c is None else c
        self.R200 = (3 * M200 / (4 * np.pi * 200 * RHO_CRIT))**(1 / 3)
        self.rs = self.R200 / self.c
        self.rhos = M200 / (4 * np.pi * self.rs**3 * mu(self.c))

    def rho(self, r):
        x = np.asarray(r) / self.rs
        return self.rhos / (x * (1 + x)**2)

    def M(self, r):
        return 4 * np.pi * self.rhos * self.rs**3 * mu(np.asarray(r) / self.rs)

    def g(self, r):
        return G * self.M(r) / np.asarray(r)**2

    def q0(self):
        return FC * 2 * np.pi * G * self.rhos * self.rs

    def R_delta(self, D):
        f = lambda r: self.M(r) / (4 / 3 * np.pi * r**3) - D * RHO_CRIT
        return brentq(f, 1e-3 * self.rs, 50 * self.R200)


def nfw_from_M500(M500):
    def f(lm):
        n = NFW(10**lm)
        return np.log10(n.M(n.R_delta(500))) - np.log10(M500)
    return NFW(10**brentq(f, np.log10(M500), np.log10(M500) + 1.0))


def delta_sel(n, r, pen, saturate=True):
    """Selection energy density Delta (Msun (km/s)^2 / kpc^3) at fixed charge."""
    q = FC * n.g(r)
    rho = FC * n.rho(r)
    cost = (U1S(q) if saturate else U1(q)) / (4 * np.pi * G)
    return cost - rho * SIG**2 + pen * RHOBAR_C * SIG**2


def neg_ranges(n, pen, saturate=True, rmin=1e-3, rmax_fac=5.0, N=40000):
    r = np.logspace(np.log10(rmin), np.log10(rmax_fac * n.R200), N)
    neg = delta_sel(n, r, pen, saturate) < 0
    out, i = [], 0
    while i < len(r):
        if neg[i]:
            j = i
            while j + 1 < len(r) and neg[j + 1]:
                j += 1
            out.append((r[i], r[j]))
            i = j + 1
        else:
            i += 1
    return out


def r_qa0(n):
    if n.q0() <= A0:
        return 0.0
    return brentq(lambda r: FC * n.g(r) - A0, 1e-6, 10 * n.R200)
