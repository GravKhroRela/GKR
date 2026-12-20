"""V1255 - thermal layers (note sections 19-20) and ideal Bose atmosphere (section 21)."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import zeta, gamma


def _pts(y, Th):
    # Delta where Delta*s = Theta
    dt = np.sqrt((-y * y + np.sqrt(y**4 + 4 * Th * Th)) / 2) if Th > 0 else 0.0
    return [p for p in (dt, 3 * dt, 10 * dt, 30 * dt) if 0 < p < 1 / 3]


def D_Th(y, Th):
    if Th == 0:
        return y * (np.sqrt(1 + 9 * y * y) - 3 * y)
    f = lambda d: (d / np.sqrt(y * y + d * d)) * np.tanh(d * np.sqrt(y * y + d * d) / Th)
    return 3 * y * quad(f, 0, 1 / 3, points=_pts(y, Th), limit=400, epsabs=1e-15, epsrel=1e-12)[0]


def G0(y):
    f = lambda d: d * d - d * np.sqrt(y * y + d * d)
    return 3 * quad(f, 0, 1 / 3, epsabs=1e-15, epsrel=1e-13)[0]


def dG(y, Th):
    """G_Th - G_0 (r_g = 1) and its Theta derivative at fixed y"""
    if Th == 0:
        return 0.0, 0.0
    def a(d): return 2 * d * np.sqrt(y * y + d * d) / Th
    f1 = lambda d: np.log1p(np.exp(-a(d)))
    f2 = lambda d: a(d) / (np.exp(a(d)) + 1)
    pts = _pts(y, Th)
    I1 = quad(f1, 0, 1 / 3, points=pts, limit=400, epsabs=1e-18, epsrel=1e-12)[0]
    I2 = quad(f2, 0, 1 / 3, points=pts, limit=400, epsabs=1e-18, epsrel=1e-12)[0]
    return -3 * Th * I1, -3 * I1 - 3 * I2


def y_of_w(w, Th):
    return brentq(lambda y: 6 * D_Th(y, Th) - w, 1e-14, 10.0, xtol=1e-16, rtol=1e-14)


def v_Th(w, Th):
    """reduced rotor potential at temperature Theta (Legendre transform, eq. 19.3) and the layer energy
    e_R = v_Th - Th dv_Th/dTh - v_0 at fixed w"""
    y = y_of_w(w, Th)
    g, gT = dG(y, Th)
    vT = 72 * (y * w / 6 + G0(y) + g) - w * w
    y0 = y_of_w(w, 0.0)
    v0 = 72 * (y0 * w / 6 + G0(y0)) - w * w
    eR = vT - Th * 72 * gT - v0
    return vT, v0, eR, 12 * y - 2 * w, 12 * y0 - 2 * w


def chiR(Th):
    return 3 * quad(lambda d: np.tanh(d * d / Th), 0, 1 / 3, points=_pts(0, Th), limit=400)[0]


def polylog_exp(s, x):
    """Li_s(e^{-x}) for x >= 0, s = 1.5 or 2.5"""
    x = np.atleast_1d(np.asarray(x, float))
    out = np.empty_like(x)
    big = x > 0.6
    n = np.arange(1, 400)
    out[big] = np.sum(np.exp(-np.outer(x[big], n)) / n**s, axis=1)
    xs = x[~big]
    k = np.arange(0, 30)
    fact = np.cumprod(np.concatenate([[1.0], np.arange(1, 30)]))
    ser = np.sum(zeta(s - k)[None, :] * (-xs[:, None])**k / fact[None, :], axis=1)
    out[~big] = gamma(1 - s) * xs**(s - 1) + ser
    return out
