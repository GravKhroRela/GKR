"""v26 law helpers for dossier 1128 (verifier V).

Units: kpc, Msun, km/s.  q, g in (km/s)^2/kpc.
  V'(q) = 2 q [(1 - q/a0)^(-1/2) - 1] = g_b   (cold charge at rest, lambda = 1)
  with q = a0 t (2 - t):  g_b = 2 a0 t^2 (2 - t) / (1 - t)
  U1(q) = q^2 [4 (2 + s) / (3 (1 + s)^2) - 1/2],  s = sqrt(1 - q/a0) = 1 - t
"""
import numpy as np
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model import G, A0

SIGSTAR = 248.0          # km/s
FOURPIG = 4 * np.pi * G

_t = np.concatenate([np.logspace(-9, -1, 3000), np.linspace(0.1, 1 - 1e-12, 20000)[1:]])
_g = 2 * A0 * _t ** 2 * (2 - _t) / (1 - _t)
_lg = np.log(_g)


def t_of_g(g):
    g = np.asarray(g, dtype=float)
    return np.interp(np.log(np.maximum(g, 1e-300)), _lg, _t, left=0.0, right=1.0)


def q_of_g(g):
    """charge field q = (V')^{-1}(g)  (0 <= q < a0)."""
    t = t_of_g(g)
    return A0 * t * (2 - t)


def Vprime(q):
    q = np.asarray(q, dtype=float)
    return 2 * q * ((1 - q / A0) ** -0.5 - 1)


def U1(q):
    """script-U1(q) = 4 pi G U1, (km/s)^4/kpc^2.  Finite at a0: 13/6 a0^2."""
    q = np.asarray(q, dtype=float)
    s = np.sqrt(np.clip(1 - q / A0, 0, 1))
    return q ** 2 * (4 * (2 + s) / (3 * (1 + s) ** 2) - 0.5)


def phantom_density(r, q):
    """rho = (1/4 pi G r^2) d(r^2 q)/dr on a (log) grid."""
    y = r ** 2 * q
    dy = np.gradient(y, r)
    return dy / (FOURPIG * r ** 2)


def rho_bar_charge(h=0.7, Om=0.30, fb=0.156):
    rc0 = 3 * (h / 10.0) ** 2 / (8 * np.pi * G)   # H0 in km/s/kpc = 0.1 h
    return Om * (1 - fb) * rc0


PEN = 12.6 * rho_bar_charge() * SIGSTAR ** 2    # protocol: pen = 12.6 rho_bar_c sigma*^2
