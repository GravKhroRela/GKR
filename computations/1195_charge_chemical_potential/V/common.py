"""Common tools for V_1195 (independent verifier).
Reduced radial synthesis of the rotors (protocol 1195):
  eps(b,h) = min_{X>=h} [ -1/2 (b+X)^2 + u1(X) ] - u1(h),   u1 = v + x^2/2,
  v'(x) = 2x[(1-x)^(-1/2) - 1].
Units: fields in a0, energy density in a0^2/(4 pi G).
Astro units: kpc, km/s, Msun; accelerations in (km/s)^2/kpc."""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6            # kpc (km/s)^2 / Msun
A0 = 3493.0               # (km/s)^2/kpc
RHO_C = 136.0             # Msun/kpc^3
LOG_M1, N_MO, BETA, GAMMA = 11.590, 0.0351, 1.376, 0.608


def vp(x):
    """v'(x) = 2x[(1-x)^-1/2 - 1] = 2x t/s, s = sqrt(1-x), t = 1-s = x/(1+s) (stable); +inf for x >= 1."""
    x = np.asarray(x, dtype=float)
    out = np.full_like(x, np.inf)
    m = x < 1
    s = np.sqrt(1 - x[m]); t = x[m] / (1 + s)
    out[m] = 2 * x[m] * t / s
    return out


def v(x):
    """v(x) = t^3 (8/3 - t), t = 1 - sqrt(1-x) = x/(1+sqrt(1-x))  (= 8/3 - 4s + 4/3 s^3 - x^2, stable form)."""
    x = np.minimum(np.asarray(x, dtype=float), 1.0)
    t = x / (1 + np.sqrt(1 - x))
    return t ** 3 * (8 / 3 - t)


def u1(x):
    return v(x) + 0.5 * np.asarray(x, dtype=float) ** 2


def pstar(b):
    """p with v'(p) = b (reduced units), b<=0 -> 0. Vectorised bisection, 0<=p<1."""
    b = np.atleast_1d(np.asarray(b, dtype=float))
    y = np.where(b > 0, b, 0.0)
    lo = np.zeros_like(y); hi = np.ones_like(y)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        big = 2 * mid * ((1 - mid) ** -0.5 - 1) > y
        hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
    return 0.5 * (lo + hi)


def eps(b, h):
    """reduced energy density (closed form of the constrained minimum)."""
    b = np.asarray(b, float); h = np.asarray(h, float)
    p = pstar(b)
    X = np.maximum(h, p)
    pol = h < p
    out = -0.5 * (b + h) ** 2                      # closed branch (X = h)
    hh = np.where(pol, h, 0.0); bb = np.where(pol, b, 0.0); pp = np.where(pol, p, 0.0)
    pol_val = -0.5 * bb ** 2 - bb * pp + v(pp) - v(hh) - 0.5 * hh ** 2
    return np.where(pol, pol_val, out)


def g_bar(b, h):
    b = np.atleast_1d(np.asarray(b, float)); h = np.atleast_1d(np.asarray(h, float))
    return b + np.maximum(h, pstar(b))


def g_mob(b, h):
    b = np.atleast_1d(np.asarray(b, float)); h = np.atleast_1d(np.asarray(h, float))
    return h + np.minimum(vp(h), b)


# ---------------- astrophysics ----------------
def mstar_moster(m200):
    x = m200 / 10 ** LOG_M1
    return m200 * 2 * N_MO / (x ** -BETA + x ** GAMMA)


def m200_from_mstar(ms, cap=True):
    f = lambda lm: np.log10(mstar_moster(10 ** lm)) - np.log10(ms)
    m = 10 ** brentq(f, 8.0, 14.5)          # low-mass branch root
    if cap:
        m = min(m, ms / N_MO)
    return m


def c200_dm14(m200):
    return 10 ** (0.905 - 0.101 * np.log10(m200 / (1e12 / 0.7)))


class NFW:
    def __init__(self, m200, D=1.0):
        self.m200 = m200; self.D = D
        self.c = c200_dm14(m200)
        self.r200 = (3 * m200 / (4 * np.pi * 200 * RHO_C)) ** (1 / 3)
        self.rs = self.r200 / self.c
        self.mu = np.log(1 + self.c) - self.c / (1 + self.c)

    def mass(self, r):
        """NFW mass truncated at r200 (constant beyond), divided by D."""
        x = np.minimum(np.asarray(r, float), self.r200) / self.rs
        return self.m200 * (np.log(1 + x) - x / (1 + x)) / self.mu / self.D


def mass_expdisk_sph(r, Mb, Rd):
    """spherical-equivalent exponential disk: M(<r) = Mb[1-(1+r/Rd)exp(-r/Rd)]."""
    x = np.asarray(r, float) / Rd
    return Mb * (1 - (1 + x) * np.exp(-x))
