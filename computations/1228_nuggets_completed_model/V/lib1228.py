"""Shared helpers for dossier 1228 (V). Units: a0 = 1, B = 6 a0 unless stated.

Rotor energy (eq:Frot):  F_lam(y) = y^2/2 + lam * Gt(y),
Gt(y) = int_0^{1/3} N(xi) (xi - sqrt(xi^2 + y^2)) dxi,  N(xi) = 3 xi.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

A0 = 1.0
B = 6.0 * A0
CUT = 1.0 / 3.0


def Gt(y):
    return y**3 - ((1.0 + 9.0 * y**2) ** 1.5 - 1.0) / 27.0


def Gt_quad(y, N=lambda x: 3.0 * x, cut=CUT):
    return quad(lambda x: N(x) * (x - np.hypot(x, y)), 0.0, cut, limit=200)[0]


def s_of_y(y):
    """s = <Delta/sqrt(Delta^2+y^2)> = sqrt(1+9y^2) - 3y  (= int N/E)."""
    return np.sqrt(1.0 + 9.0 * y**2) - 3.0 * y


def F(y, lam):
    return 0.5 * y**2 + lam * Gt(y)


def U1_closed(p):
    """eq:U1, a0 = 1, p <= 1."""
    s = np.sqrt(1.0 - p)
    return p**2 * (4.0 * (2.0 + s) / (3.0 * (1.0 + s) ** 2) - 0.5)


def law_parametric(y, lam=1.0):
    """Cold-charge equilibrium at activity lam, parameter y (reduced rotor field).
    d = lam*y*s (pair amplitude), p = B d, g_b = 2B(y - d), g = g_b + p."""
    s = s_of_y(y)
    d = lam * y * s
    p = B * d
    gb = 2.0 * B * (y - d)
    return gb, gb + p, p
