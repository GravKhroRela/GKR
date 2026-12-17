"""Core reduced model of the author's notes (17 Dec 2026), rebuilt independently.

Units: r = R/r_b, r_b = sqrt(G M_b/a0), V_f = (G M_b a0)^(1/4), fields in a0,
energies in M_b V_f^2, energy density in a0^2/(4 pi G) with weight r^2 dr.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

# physical constants (SI)
G = 6.6743e-11
GMSUN = 1.32712440018e20     # m^3 s^-2
MSUN = GMSUN / G
KPC = 3.0856775814913673e19
GYR = 3.156e16
A0 = 1.132e-10
MB = 6e10 * MSUN

RB = np.sqrt(6e10 * GMSUN / A0)            # m
VF = (6e10 * GMSUN * A0) ** 0.25            # m/s
RB_KPC = RB / KPC
VF_KMS = VF / 1e3

# ---------------------------------------------------------------- v26 target
def Vpot(p):
    s = np.sqrt(1.0 - p)
    return (1 - s) ** 3 * (5.0 / 3.0 + s)

def dVpot(p):
    s = np.sqrt(1.0 - p)
    return 2 * p * (1 / s - 1)

def pstar(b):
    """V'(p*) = b."""
    return brentq(lambda p: dVpot(p) - b, 0.0, 1.0 - 1e-15, xtol=1e-16, rtol=1e-15)

def gstar(b):
    return b + pstar(b)

# ---------------------------------------------------------------- spectra
class Spectrum:
    """Neutral-band contrast A(t); I(a) = int_0^1 A(t) t / sqrt(t^2+a^2) dt."""
    def __init__(self, kind, A=None, l=None, u=None):
        self.kind = kind
        self.A, self.l, self.u = A, l, u

    def I(self, a):
        base = np.sqrt(1 + a * a) - a
        if self.kind == 'uniform':
            return self.A * base
        if self.kind == 'window':      # A = 1 outside [l,u], 0 inside
            return base - (np.sqrt(self.u ** 2 + a * a) - np.sqrt(self.l ** 2 + a * a))
        raise ValueError

    def C(self):
        """C = 3 int t^2 (1-A) dt."""
        if self.kind == 'uniform':
            return 1 - self.A
        return self.u ** 3 - self.l ** 3

    def delta(self):
        if self.kind == 'uniform':
            return 1 - self.A
        return self.u - self.l

    def f(self):
        d = self.delta()
        return 2 * d / (1 + d)

    # n(a) = 4a(1 - I), g(a) = 2a + n/2
    def n_of_a(self, a):
        return 4 * a * (1 - self.I(a))

    def g_of_a(self, a):
        return 2 * a + 0.5 * self.n_of_a(a)

    def a_of_g(self, g):
        return brentq(lambda a: self.g_of_a(a) - g, 0.0, max(1.0, g), xtol=1e-17, rtol=1e-15)

    def a_of_n(self, n):
        return brentq(lambda a: self.n_of_a(a) - n, 0.0, max(1.0, n), xtol=1e-17, rtol=1e-15)

    def nA(self, g):
        return self.n_of_a(self.a_of_g(g))

    def GA(self, n):
        return self.g_of_a(self.a_of_n(n))

    def dGA_dn(self, n, h=1e-7):
        return (self.GA(n * (1 + h)) - self.GA(n * (1 - h))) / (2 * n * h)


FULL = Spectrum('uniform', A=1.0)
UNIF = Spectrum('uniform', A=18.0 / 19.0)
WIN = Spectrum('window', l=0.080976, u=0.133340)

def r_of_kpc(R):
    return R / RB_KPC

def target(r, spec):
    """Compact baryons: b = 1/r^2. Returns g*, q*, m*, u*^2 = g* r."""
    b = 1.0 / r ** 2
    g = gstar(b)
    n = spec.nA(g)
    q = n - b
    return dict(b=b, g=g, n=n, q=q, m=r * r * q, u2=g * r, x=g - n, p=g - b)

def dm_dr(r, spec, h=1e-5):
    return (target(r * (1 + h), spec)['m'] - target(r * (1 - h), spec)['m']) / (2 * r * h)
