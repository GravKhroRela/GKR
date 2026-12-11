"""Common constants and functions for dossier 1124 verifier (V)."""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6            # kpc (km/s)^2 / Msun
A0 = 3493.0               # (km/s)^2/kpc  (1.132e-10 m/s^2)
SIG = 248.0               # km/s
KU = 6.1e12               # Msun (km/s)^2 / kpc
h = 0.7
RHO_CRIT = 277.536627 * h**2   # Msun/kpc^3  (2.775e11 h^2 Msun/Mpc^3)
OM_C = 0.26
OM_M = 0.31               # Planck-like; Omega_b = 0.05
FC = OM_C / OM_M          # charge fraction of total NFW mass
RHOBAR_C = OM_C * RHO_CRIT
PEN = {'birth': 25.1, 'coex': 12.6, 'return': 6.3}

def U1(p):
    """Polarisation energy density times 4 pi G: (km/s)^4/kpc^2. p <= a0, inf beyond."""
    p = np.asarray(p, float)
    out = np.full_like(p, np.inf)
    ok = p <= A0
    s = np.sqrt(1.0 - p[ok] / A0)
    out[ok] = p[ok]**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)
    return out

def c200_DM14(M200):
    """Dutton & Maccio 2014 NFW c200 at z=0, M200 in Msun."""
    return 10**(0.905 - 0.101 * np.log10(M200 * h / 1e12))

def mu(x):
    return np.log1p(x) - x / (1 + x)

class NFW:
    def __init__(self, M200):
        self.M200 = M200
        self.c = c200_DM14(M200)
        self.R200 = (3 * M200 / (4 * np.pi * 200 * RHO_CRIT))**(1 / 3)
        self.rs = self.R200 / self.c
        self.rhos = M200 / (4 * np.pi * self.rs**3 * mu(self.c))
    def rho(self, r):
        x = r / self.rs
        return self.rhos / (x * (1 + x)**2)
    def M(self, r):
        return 4 * np.pi * self.rhos * self.rs**3 * mu(r / self.rs)
    def g(self, r):
        return G * self.M(r) / r**2
    def R_delta(self, D):
        f = lambda r: self.M(r) / (4 / 3 * np.pi * r**3) - D * RHO_CRIT
        return brentq(f, 1e-3 * self.rs, 50 * self.R200)

def nfw_from_M500(M500):
    """Find NFW (DM14 c200) whose M500 equals M500."""
    def f(lm):
        n = NFW(10**lm); r5 = n.R_delta(500); return np.log10(n.M(r5)) - np.log10(M500)
    lm = brentq(f, np.log10(M500), np.log10(M500) + 1.0)
    return NFW(10**lm)
