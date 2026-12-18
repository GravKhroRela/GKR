"""Dossier 1215 - verifier V. Shared tools, written from the article v26.2 formulas only.
Units: kpc, km/s, Msun. Energy densities in Msun (km/s)^2 / kpc^3.
"""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6                 # kpc (km/s)^2 / Msun
FOURPIG = 4 * np.pi * G
A0 = 3493.0                    # (km/s)^2/kpc  (= 1.13e-10 m/s^2, value used in 1111/1114)
SIGS = 248.0                   # sigma_* (km/s), article range 235-260
C = 2.998e5                    # km/s
H0 = 67.4                      # km/s/Mpc
RHOCRIT = 2.775e11 * (H0 / 100)**2 / 1e9   # Msun/kpc^3
RHOBAR = 0.26 * RHOCRIT        # mean charge density today
D = 25.1 * RHOBAR * SIGS**2    # Pi(lam) = D lam/(1+lam): birth threshold Pi'(0)=D = 25.1 rhobar sig*^2
PI1 = D / 2                    # Pi(1): coexistence 12.6 rhobar
KU = 6.1e12                    # Msun (km/s)^2 / kpc  (v26 value, 1114)
GYR = 0.9778                   # 1 kpc/(km/s) = 0.9778 Gyr
TH = 13.8 / GYR                # Hubble time in kpc/(km/s)


def s_of(p):
    return np.sqrt(np.clip(1 - p / A0, 1e-300, None))


def Vfun(p):                   # calV(p) = a0^2 (1-s)^3 (5/3 + s)
    s = s_of(p)
    return A0**2 * (1 - s)**3 * (5 / 3 + s)


def Vp(p):                     # calV'(p) = 2p(1/s - 1)
    s = s_of(p)
    return 2 * p * (1 / s - 1)


def Vpp(p):
    s = s_of(p)
    return 1 / s + 1 / s**3 - 2


def U1(p):
    return 0.5 * p**2 + Vfun(p)


def q_law(gb):
    """law: calV'(q) = g_b (cold charge, lam=1, kappa=0)."""
    gb = np.atleast_1d(np.asarray(gb, float))
    out = np.empty_like(gb)
    for i, g in enumerate(gb):
        out[i] = 0.0 if g <= 0 else brentq(lambda q: Vp(q) - g, 0.0, A0 * (1 - 1e-15), xtol=1e-14, rtol=1e-14)
    return out


class Galaxy:
    """Hernquist baryons M_b, a_b; domain charge M_c (conserved label count N_k)."""
    def __init__(self, Mb, rex, ab=3.0, name=""):
        self.Mb, self.ab, self.rex, self.name = Mb, ab, rex, name
        self.Vf = (G * Mb * A0)**0.25
        self.Mc = self.Mlaw(rex)[0]          # inventory = law charge enclosed at exhaustion radius
    def Mbar(self, r):
        r = np.asarray(r, float); return self.Mb * r**2 / (r + self.ab)**2
    def gb(self, r):
        r = np.asarray(r, float); return G * self.Mbar(r) / r**2
    def Mlaw(self, r):
        r = np.atleast_1d(np.asarray(r, float)); return r**2 * q_law(self.gb(r)) / G
    def rho_law(self, r, h=1e-4):
        r = np.atleast_1d(np.asarray(r, float))
        dM = (self.Mlaw(r * (1 + h)) - self.Mlaw(r * (1 - h))) / (2 * h * r)
        return dM / (4 * np.pi * r**2)


# article sample (r_ex from v26.2, Kravtsov inventory)
SAMPLE = [Galaxy(3e9, 107.0, 1.0, "Mb=3e9"), Galaxy(3e10, 137.0, 2.0, "Mb=3e10"),
          Galaxy(6e10, 180.0, 3.0, "MW 6e10"), Galaxy(1e11, 254.0, 4.0, "Mb=1e11")]
