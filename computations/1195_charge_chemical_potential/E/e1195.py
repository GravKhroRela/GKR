"""Dossier 1195 / E.

Reduction (brouillon v26.2.5, annexe I), units a0 for fields:
  eps(b, h) = -1/2 (b + X)^2 + u1(X) - u1(h),  X = max(h, p(b)),  u1 = v + x^2/2,  v'(x) = 2x[(1-x)^(-1/2) - 1]
  g_bar = b + max(h, p),  g_mob = h + min(v'(h), b).
Q1b: Delta mu_c(r) = int_r^Rw a0 (b - v'(h)) dr' where h < p (charge less bound in the polarised phase).
Q2:  shells model -> forces from -dE/dr_i versus formulas; energy conservation in a leapfrog run.
Q3:  adiabatic response of an inherited NFW charge when the domain opens (circular orbits, r^3 g conserved).
Units: kpc, km/s, Msun.
"""
import sys
import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, "/home/claude/gkr/dossier_1193/E")
from e1193 import moster_mstar, halo_from_mstar, nfw_mass, G, A0  # noqa: E402


def vprime(x):
    x = np.asarray(x, float)
    return 2 * x * (1 / np.sqrt(1 - np.minimum(x, 1 - 1e-15)) - 1)


def v(x):
    # v(x) = (1-s)^3 (5/3 + s), s = sqrt(1-x)  (article eq. E0, units a0^2)
    s = np.sqrt(1 - np.minimum(x, 1 - 1e-15))
    return (1 - s) ** 3 * (5.0 / 3 + s)


def u1(x):
    return v(x) + 0.5 * np.asarray(x) ** 2


def pstar(b):
    b = np.atleast_1d(np.asarray(b, float))
    out = np.zeros_like(b)
    for i, bb in enumerate(b):
        if bb > 0:
            out[i] = brentq(lambda p: float(vprime(p)) - bb, 0, 1 - 1e-15, xtol=1e-16)
    return out


def eps(b, h):
    p = pstar(b)
    X = np.maximum(h, p)
    return -0.5 * (b + X) ** 2 + u1(X) - u1(h)


def g_bar(b, h):
    return b + np.maximum(h, pstar(b))


def g_mob(b, h):
    return h + np.minimum(vprime(h), b)


def galaxy(ms, rd, capped=True):
    m200 = halo_from_mstar(ms)
    if capped:
        m200 = min(m200, ms / 0.0351)
    r200 = (3 * m200 / (4 * np.pi * 200 * 136.0)) ** (1 / 3)
    return m200, r200


def mb_enc(r, ms, rd):
    x = r / rd
    return ms * (1 - (1 + x) * np.exp(-x))
