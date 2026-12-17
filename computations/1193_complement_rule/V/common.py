"""Common tools for V_1193: the law (p_star), NFW charge, Moster 2013, Dutton & Maccio 2014.
Units: kpc, km/s, Msun. Accelerations in (km/s)^2/kpc."""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6           # kpc (km/s)^2 / Msun
A0 = 3493.0              # (km/s)^2/kpc  (= 1.132e-10 m/s^2)
RHO_C = 136.0            # Msun/kpc^3, protocol value (h = 0.7)
H_DM = 0.7

# Moster, Naab & White 2013, z = 0
LOG_M1, N_MO, BETA, GAMMA = 11.590, 0.0351, 1.376, 0.608


def pstar(gb, a0=A0):
    """Supplement of the law: solve 2p[(1-p/a0)^(-1/2) - 1] = gb, 0 <= p < a0.
    gb <= 0 -> 0 (no supplement for non-positive baryonic field). Vectorised bisection."""
    gb = np.atleast_1d(np.asarray(gb, dtype=float))
    y = np.where(gb > 0, gb / a0, 0.0)
    lo = np.zeros_like(y)
    hi = np.ones_like(y)
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        f = 2 * mid * ((1 - mid) ** -0.5 - 1)
        big = f > y
        hi = np.where(big, mid, hi)
        lo = np.where(big, lo, mid)
    return 0.5 * (lo + hi) * a0


def mstar_moster(m200):
    x = m200 / 10 ** LOG_M1
    return m200 * 2 * N_MO / (x ** -BETA + x ** GAMMA)


def m200_from_mstar(ms):
    f = lambda lm: np.log10(mstar_moster(10 ** lm)) - np.log10(ms)
    return 10 ** brentq(f, 7.0, 17.5)


def c200_dm14(m200):
    return 10 ** (0.905 - 0.101 * np.log10(m200 / (1e12 / H_DM)))


def r_delta(m, delta=200.0):
    return (3 * m / (4 * np.pi * delta * RHO_C)) ** (1 / 3)


class NFW:
    def __init__(self, m200):
        self.m200 = m200
        self.c = c200_dm14(m200)
        self.r200 = r_delta(m200)
        self.rs = self.r200 / self.c
        self.mu_c = np.log(1 + self.c) - self.c / (1 + self.c)
        self.rhos = m200 / (4 * np.pi * self.rs ** 3 * self.mu_c)

    def mass(self, r):
        x = np.asarray(r) / self.rs
        return self.m200 * (np.log(1 + x) - x / (1 + x)) / self.mu_c

    def g(self, r):
        r = np.asarray(r, dtype=float)
        return G * self.mass(r) / r ** 2

    def r_mean_density(self, delta, extra_mass=None):
        """radius where mean enclosed density = delta*rho_c (NFW mass only, or plus extra_mass(r))."""
        def f(lr):
            r = 10 ** lr
            m = self.mass(r) + (extra_mass(r) if extra_mass else 0.0)
            return np.log10(m / (4 / 3 * np.pi * r ** 3)) - np.log10(delta * RHO_C)
        return 10 ** brentq(f, -2, 5)
