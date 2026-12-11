"""Shared cluster model for dossier 1127 (verifier V).

Units: kpc, Msun, km/s.  G = 4.30091e-6 kpc (km/s)^2 / Msun.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline

G = 4.30091e-6
H0 = 70.0                      # km/s/Mpc, h = 0.7 (protocol)
h = H0 / 100.0
OM, OL = 0.30, 0.70            # Planck-like flat cosmology
Z = 0.25
FB = 0.156                     # baryon fraction (protocol)
A0_SI = 1.132e-10              # m/s^2, v26 a0
A0 = A0_SI * 3.0857e19 / 1e6   # -> (km/s)^2 / kpc


def rho_crit(z=Z):
    Hz = H0 * np.sqrt(OM * (1 + z) ** 3 + OL) / 1e3      # km/s/kpc
    return 3 * Hz ** 2 / (8 * np.pi * G)                  # Msun/kpc^3


def c200_dm14(M200, z=Z):
    """Dutton & Maccio 2014, NFW, 200c. M200 in Msun."""
    b = -0.101 + 0.026 * z
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * z ** 1.21)
    return 10 ** (a + b * np.log10(M200 * h / 1e12))


class NFW:
    def __init__(self, M200, c=None, z=Z):
        self.M200 = M200
        self.c = c200_dm14(M200, z) if c is None else c
        self.r200 = (3 * M200 / (800 * np.pi * rho_crit(z))) ** (1 / 3)
        self.rs = self.r200 / self.c
        self.mc = np.log(1 + self.c) - self.c / (1 + self.c)

    def M(self, r):
        x = np.asarray(r) / self.rs
        return self.M200 * (np.log(1 + x) - x / (1 + x)) / self.mc

    def rho(self, r):
        x = np.asarray(r) / self.rs
        rhos = self.M200 / (4 * np.pi * self.rs ** 3 * self.mc)
        return rhos / (x * (1 + x) ** 2)

    def rDelta(self, Delta, z=Z):
        f = lambda r: self.M(r) - Delta * rho_crit(z) * 4 / 3 * np.pi * r ** 3
        return brentq(f, 1e-3 * self.r200, 10 * self.r200)


class Hernquist:
    def __init__(self, Mstar, Re):
        self.Ms = Mstar
        self.a = Re / 1.8153

    def M(self, r):
        r = np.asarray(r)
        return self.Ms * r ** 2 / (r + self.a) ** 2

    def rho(self, r):
        r = np.asarray(r)
        return self.Ms * self.a / (2 * np.pi * r * (r + self.a) ** 3)


class BetaGas:
    """beta-model, M_gas(<R500) = fgas * M500."""
    def __init__(self, halo, fgas=0.12, rc_frac=0.1, beta=2 / 3):
        self.R500 = halo.rDelta(500)
        self.M500 = halo.M(self.R500)
        self.rc = rc_frac * self.R500
        self.beta = beta
        self._rg = np.logspace(-4, np.log10(20 * halo.r200), 4000)
        prof = (1 + (self._rg / self.rc) ** 2) ** (-1.5 * beta)
        # cumulative mass with unit central density (trapezoid on log grid)
        integrand = 4 * np.pi * self._rg ** 3 * prof
        lr = np.log(self._rg)
        cum = np.concatenate([[0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(lr))])
        cum += 4 * np.pi * self._rg[0] ** 3 / 3
        self._cum = cum
        m500 = np.interp(np.log(self.R500), lr, cum)
        self.rho0 = fgas * self.M500 / m500

    def M(self, r):
        return self.rho0 * np.interp(np.log(np.asarray(r)), np.log(self._rg), self._cum)

    def rho(self, r):
        return self.rho0 * (1 + (np.asarray(r) / self.rc) ** 2) ** (-1.5 * self.beta)


def contract(halo, Mb_final, variant, A=0.85, w=0.8, fb=FB, ri=None):
    """Return (r_f, M_charge_f(r_f)).  Initial: total NFW, charge = (1-fb) NFW.
    Mb_final: callable, final baryon mass profile (all baryons that move).
    variant: 'none', 'gnedin', 'blumenthal'."""
    if ri is None:
        ri = np.logspace(np.log10(1e-5 * halo.r200), np.log10(5 * halo.r200), 3000)
    Mdm = (1 - fb) * halo.M(ri)
    if variant == 'none':
        return ri, Mdm
    r0 = halo.r200
    if variant == 'gnedin':
        rbar = lambda r: A * r0 * (r / r0) ** w
    elif variant == 'blumenthal':
        rbar = lambda r: r
    else:
        raise ValueError(variant)
    rf = np.empty_like(ri)
    for k, r in enumerate(ri):
        lhs = r * halo.M(rbar(r))
        mdm_bar = (1 - fb) * halo.M(rbar(r))
        f = lambda x: x * (Mb_final(rbar(x)) + mdm_bar) - lhs
        lo, hi = r * 1e-4, r * 10
        rf[k] = brentq(f, lo, hi, xtol=1e-12 * r, rtol=1e-12)
    return rf, Mdm


class Profile:
    """Smooth mass profile from samples (r, M) -> density and log-slope."""
    def __init__(self, r, M):
        o = np.argsort(r)
        r, M = r[o], M[o]
        keep = np.concatenate([[True], np.diff(r) > 0])
        self.lr, self.lM = np.log(r[keep]), np.log(M[keep])
        self.sp = CubicSpline(self.lr, self.lM)

    def M(self, r):
        return np.exp(self.sp(np.log(r)))

    def rho(self, r):
        lr = np.log(r)
        s = self.sp(lr, 1)
        return s * np.exp(self.sp(lr)) / (4 * np.pi * np.asarray(r) ** 3)

    def slope(self, r):
        """-dln rho/dln r"""
        lr = np.log(r)
        s, s1 = self.sp(lr, 1), self.sp(lr, 2)
        return -(s1 / s + s - 3)


def fit_slope(rho_fn, r1, r2, n=200):
    """gamma from least-squares fit of ln rho vs ln r on log-spaced points."""
    r = np.logspace(np.log10(r1), np.log10(r2), n)
    p = np.polyfit(np.log(r), np.log(rho_fn(r)), 1)
    return -p[0]


def mean_local_slope(rho_fn, r1, r2):
    return -(np.log(rho_fn(r2)) - np.log(rho_fn(r1))) / np.log(r2 / r1)
