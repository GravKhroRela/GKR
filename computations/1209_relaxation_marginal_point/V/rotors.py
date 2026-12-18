"""Shared numerics for the rotor function W_t and the law g_N(a).

Units: a0 = 1, z = a / 6, spectrum weight rho(Delta) = 3 Delta on [0, c], c = 1/3.
G(y) = 3 int_0^c Delta (Delta - sqrt(Delta^2 + y^2)) dDelta  (T = 0)
At T > 0 each two-level system contributes -T ln[2 cosh(E/T)], E = sqrt(Delta^2+y^2),
measured from its y = 0 value.
F(y) = y^2/2 + G(y);  W_t(z) = min_y [F(y) + (z-y)^2/2];  W_t'(z) = z - y*(z).
Law: g_N = eps * a + 12 W_t'(a/6).
"""
import numpy as np
from scipy.optimize import brentq

C = 1.0 / 3.0
_xg, _wg = np.polynomial.legendre.leggauss(400)


def _nodes(lo, hi):
    x = 0.5 * (hi - lo) * _xg + 0.5 * (hi + lo)
    w = 0.5 * (hi - lo) * _wg
    return x, w


def G0(y):
    y = abs(y)
    return C**3 - (C**2 + y**2) ** 1.5 + y**3


def dG0(y):
    return -3 * y * np.sqrt(C**2 + y**2) + 3 * y * abs(y)


def make_spectrum(kind="marginal", gap=0.0, s=1.0, amp=1.0, T=0.0):
    """Return dF(y) for a generalized spectrum rho(Delta) = amp * A_s * Delta^s on [gap, c].
    A_s chosen so that int rho/Delta = 1 when gap = 0 (marginal normalization).
    T: temperature (two-level free energy)."""
    A = s * C ** (-s)  # int_0^c A Delta^(s-1) = 1   (s=1 -> A=3)
    # split integration to resolve small Delta
    edges = np.unique(np.concatenate([[gap], np.geomspace(max(gap, 1e-9), C, 30)]))
    edges = edges[edges >= gap]
    xs, ws = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        x, w = _nodes(lo, hi)
        xs.append(x); ws.append(w)
    D = np.concatenate(xs); W = np.concatenate(ws)
    rho = amp * A * D**s

    def dG(y):
        E = np.sqrt(D**2 + y**2)
        if T > 0:
            th = np.tanh(E / T)
        else:
            th = 1.0
        return -y * np.sum(W * rho * th / E)

    def dF(y):
        return y + dG(y)

    return dF


def law(z, dF, eps):
    """g_N / a0 at a = 6 z (a0 = 1). Returns g_N, y*."""
    z = np.atleast_1d(z)
    g = np.empty_like(z); ys = np.empty_like(z)
    for i, zz in enumerate(z):
        if zz == 0:
            g[i] = 0; ys[i] = 0; continue
        h = lambda y: dF(y) + y - zz
        hi = zz
        while h(hi) < 0:
            hi *= 2
        y = brentq(h, 0.0, hi, xtol=1e-300, rtol=1e-15, maxiter=500)
        ys[i] = y
        g[i] = 6 * eps * zz + 12 * (zz - y)
    return g, ys


def energy(z, g):
    """e(a) = int_0^a g_N da' (a0 = 1); a = 6 z.  Trapezoid from z=0 (z grid must start at 0)."""
    a = 6 * z
    e = np.concatenate([[0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(a))])
    return e


def logslope(z, g):
    a = 6 * z
    return np.gradient(np.log(a), np.log(np.abs(g)))
