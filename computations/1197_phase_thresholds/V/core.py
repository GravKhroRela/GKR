"""Core functions for dossier 1197 (V). Units: a0 for accelerations, kpc, Msun, km/s."""
import numpy as np
from scipy.optimize import brentq

A0 = 3493.0            # (km/s)^2/kpc  (= 1.132e-10 m/s^2)
G = 4.30091e-6         # kpc (km/s)^2 / Msun
RHO_CRIT = 136.0       # Msun/kpc^3
RHO_BAR_C = 0.26 * RHO_CRIT
RHO_COEX = 12.6 * RHO_BAR_C
SIGMA_STAR = 248.0     # km/s
FB_COS = 0.157
ENERGY_UNIT = A0**2 / (4 * np.pi * G)   # Msun (km/s)^2 / kpc^3


def v(x):
    """v(x) = t^3 (8/3 - t), t = x/(1+sqrt(1-x)) (stable form)."""
    x = np.asarray(x, float)
    t = x / (1.0 + np.sqrt(1.0 - x))
    return t**3 * (8.0 / 3.0 - t)


def vp(x):
    """v'(x) = 2x[(1-x)^(-1/2) - 1], written stably: 2x * x/(s(1+s)), s = sqrt(1-x)."""
    x = np.asarray(x, float)
    s = np.sqrt(1.0 - x)
    return 2.0 * x * x / (s * (1.0 + s))


def u1(x):
    return v(x) + 0.5 * np.asarray(x, float)**2


def pstar_scalar(b):
    if b <= 0:
        return 0.0
    # v'(p)=b on (0,1); v' monotone from 0 to inf
    hi = 1.0 - 1e-16
    return brentq(lambda x: float(vp(x)) - b, 0.0, hi, xtol=1e-15, rtol=1e-14, maxiter=500)


def pstar(b):
    b = np.atleast_1d(np.asarray(b, float))
    out = np.array([pstar_scalar(bi) for bi in b.ravel()]).reshape(b.shape)
    return out


def eps(b, h, X):
    return -0.5 * (b + X)**2 + u1(X) - u1(h)


def eps_open(b, h):
    p = pstar(b)
    return eps(b, h, np.maximum(h, p))


def eps_closed(b, h):
    return eps(b, h, h)


def gain_open(b, h):
    p = pstar(b)
    g = b * (p - h) - (v(p) - v(h))
    return np.where(h < p, g, 0.0)


def acc_open(b, h):
    p = pstar(b)
    gbar = b + np.maximum(h, p)
    gmob = h + np.minimum(vp(np.minimum(h, 1 - 1e-15)), b)
    return gbar, gmob


def acc_closed(b, h):
    return b + h, b + h
