"""Core functions and halo models for dossier 1198 (V). Units: kpc, Msun, km/s; fields in units of a0."""
import numpy as np
from scipy.optimize import brentq

A0 = 3493.0                 # (km/s)^2/kpc
G = 4.30091e-6              # kpc (km/s)^2/Msun
RHO_CRIT = 136.0            # Msun/kpc^3
RHO_BAR_C = 0.26 * RHO_CRIT # mean charge density today
SIGMA_STAR = 248.0
S2 = SIGMA_STAR**2
PI_BIRTH = 25.1 * RHO_BAR_C * S2
PI_COEX = 12.6 * RHO_BAR_C * S2
PI_RET = 6.3 * RHO_BAR_C * S2
FB = 0.157
U = A0**2 / (4 * np.pi * G)  # energy-density unit a0^2/4piG, Msun (km/s)^2 kpc^-3
KAPPA = 0.1                  # kpc^2
FOURPIGK = 4 * np.pi * G * KAPPA


def v(x):
    x = np.asarray(x, float)
    t = x / (1.0 + np.sqrt(1.0 - x))     # t = 1 - s
    return t**3 * (8.0 / 3.0 - t)        # (1-s)^3 (5/3 + s) with s = 1 - t


def vp(x):
    x = np.asarray(x, float)
    s = np.sqrt(1.0 - x)
    return 2.0 * x * x / (s * (1.0 + s))


def u1(x):
    return v(x) + 0.5 * np.asarray(x, float)**2


def _ps(b):
    if b <= 0:
        return 0.0
    return brentq(lambda x: float(vp(x)) - b, 0.0, 1.0 - 1e-16, xtol=1e-15, rtol=1e-13, maxiter=500)


def pstar(b):
    b = np.atleast_1d(np.asarray(b, float))
    return np.array([_ps(x) for x in b.ravel()]).reshape(b.shape)


def gain_open(b, h, p=None):
    if p is None:
        p = pstar(b)
    g = b * (p - h) - (v(p) - v(np.minimum(h, p)))
    return np.where(h < p, g, 0.0)


# ---------------------------------------------------------------- halos
LOGM1, NMOST, BETA, GAMMA = 11.590, 0.0351, 1.376, 0.608


def c200_dm14(M200):
    return 10**(0.905 - 0.101 * np.log10(M200 / (1e12 / 0.7)))


def mstar_moster(M):
    x = M / 10**LOGM1
    return M * 2 * NMOST / (x**(-BETA) + x**GAMMA)


class Halo:
    def __init__(self, M200, fc=1 - FB, gas=True, mstar_factor=1.0):
        self.M200 = M200
        self.c = c200_dm14(M200)
        self.R200 = (3 * M200 / (4 * np.pi * 200 * RHO_CRIT))**(1 / 3)
        self.rs = self.R200 / self.c
        self.mnorm = M200 / (np.log(1 + self.c) - self.c / (1 + self.c))
        self.rho_s = self.mnorm / (4 * np.pi * self.rs**3)
        f = lambda r: self.M_nfw(r) - 500 * RHO_CRIT * 4 / 3 * np.pi * r**3
        self.R500 = brentq(f, 1e-3 * self.R200, self.R200)
        self.M500 = self.M_nfw(self.R500)
        self.fc = fc
        self.Mstar = mstar_factor * mstar_moster(M200)
        self.a_h = 0.015 * self.R200
        self.Re = 1.8153 * self.a_h          # projected half-mass radius of Hernquist
        self.has_gas = gas and (self.M500 > 3e12)
        if self.has_gas:
            self.fgas500 = 0.125 * (self.M500 / 1e15)**0.135
            self.rc = 0.1 * self.R500
            norm = self.R500 - self.rc * np.arctan(self.R500 / self.rc)
            self.Kgas = self.fgas500 * self.M500 / norm

    def M_nfw(self, r):
        y = np.asarray(r, float) / self.rs
        return self.mnorm * (np.log(1 + y) - y / (1 + y))

    def rho_nfw(self, r):
        y = np.asarray(r, float) / self.rs
        return self.rho_s / (y * (1 + y)**2)

    def M_c(self, r):
        return self.fc * self.M_nfw(r)

    def rho_c(self, r):
        return self.fc * self.rho_nfw(r)

    def M_gas(self, r):
        r = np.asarray(r, float)
        if not self.has_gas:
            return 0 * r
        return self.Kgas * (r - self.rc * np.arctan(r / self.rc))

    def M_star(self, r):
        r = np.asarray(r, float)
        return self.Mstar * r**2 / (r + self.a_h)**2

    def M_b(self, r):
        return self.M_star(r) + self.M_gas(r)

    def fields(self, r):
        r = np.asarray(r, float)
        b = G * self.M_b(r) / (A0 * r**2)
        h = G * self.M_c(r) / (A0 * r**2)
        return b, h, pstar(b)

    def Vc2(self, r):
        r = np.asarray(r, float)
        return G * (self.M_b(r) + self.M_c(r)) / r


def halo_from_M500(M500, **kw):
    f = lambda lm: np.log10(Halo(10**lm, **kw).M500) - np.log10(M500)
    return Halo(10**brentq(f, 9.0, 16.0), **kw)


def intervals(mask, r):
    out, start = [], None
    for i, m in enumerate(mask):
        if m and start is None:
            start = r[i]
        if (not m) and start is not None:
            out.append((start, r[i - 1])); start = None
    if start is not None:
        out.append((start, r[-1]))
    return out
