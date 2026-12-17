"""Q2/Q3: halo models (protocol 1197) -> h, b, p profiles, h/p, selection, predicted/law mass ratios."""
import numpy as np
from scipy.optimize import brentq
from core import *

LOGM1, NMOST, BETA, GAMMA = 11.590, 0.0351, 1.376, 0.608


def c200_dm14(M200):
    return 10**(0.905 - 0.101 * np.log10(M200 / (1e12 / 0.7)))


def R_delta_mass(Delta, M):
    return (3 * M / (4 * np.pi * Delta * RHO_CRIT))**(1 / 3)


def mstar_moster(M):
    x = M / 10**LOGM1
    return M * 2 * NMOST / (x**(-BETA) + x**GAMMA)


class Halo:
    def __init__(self, M200, charge="inherited", gas=True):
        self.M200 = M200
        self.c = c200_dm14(M200)
        self.R200 = R_delta_mass(200, M200)
        self.rs = self.R200 / self.c
        self.mnorm = M200 / (np.log(1 + self.c) - self.c / (1 + self.c))
        self.rho_s = self.mnorm / (4 * np.pi * self.rs**3)
        # M500 of the full NFW
        f = lambda r: self.M_nfw(r) - 500 * RHO_CRIT * 4 / 3 * np.pi * r**3
        self.R500 = brentq(f, 1e-3 * self.R200, self.R200)
        self.M500 = self.M_nfw(self.R500)
        self.fc = (1 - FB_COS) if charge == "inherited" else 1.0
        self.Mstar = mstar_moster(M200)
        self.a_h = 0.015 * self.R200
        self.has_gas = gas and (self.M500 > 3e12)
        if self.has_gas:
            self.fgas500 = 0.125 * (self.M500 / 1e15)**0.135
            self.rc = 0.1 * self.R500
            norm = self.R500 - self.rc * np.arctan(self.R500 / self.rc)
            self.Kgas = self.fgas500 * self.M500 / norm
        else:
            self.fgas500 = 0.0

    def M_nfw(self, r):
        y = r / self.rs
        return self.mnorm * (np.log(1 + y) - y / (1 + y))

    def rho_nfw(self, r):
        y = r / self.rs
        return self.rho_s / (y * (1 + y)**2)

    def M_c(self, r):
        return self.fc * self.M_nfw(r)

    def rho_c(self, r):
        return self.fc * self.rho_nfw(r)

    def M_gas(self, r):
        if not self.has_gas:
            return 0 * r
        return self.Kgas * (r - self.rc * np.arctan(r / self.rc))

    def M_star(self, r):
        return self.Mstar * r**2 / (r + self.a_h)**2

    def M_b(self, r):
        return self.M_star(r) + self.M_gas(r)

    def fields(self, r):
        r = np.asarray(r, float)
        b = G * self.M_b(r) / (A0 * r**2)
        h = G * self.M_c(r) / (A0 * r**2)
        p = pstar(b)
        return b, h, p

    def r_coex(self):
        f = lambda r: self.rho_c(r) - RHO_COEX
        return brentq(f, 1e-4 * self.R200, 1e3 * self.R200)

    def selection(self, r, sign=+1):
        """open if G_ouv*a0^2/4piG + sign*(rho_c - rho_coex) sigma*^2 > 0 (sign=+1: protocol)."""
        b, h, p = self.fields(r)
        Gq = gain_open(b, h) * ENERGY_UNIT
        S = Gq + sign * (self.rho_c(r) - RHO_COEX) * SIGMA_STAR**2
        possible = h < 1
        return (S > 0) & possible, Gq, b, h, p

    def ratio_pred_law(self, r, sign=+1):
        op, Gq, b, h, p = self.selection(r, sign)
        g_pred = np.where(op & (h < p), b + p, b + h)
        return g_pred / (b + p), op, b, h, p


def intervals(mask, r):
    """list of (r_start, r_end) where mask True on grid r."""
    out = []
    inrun = False
    for i, m in enumerate(mask):
        if m and not inrun:
            start = r[i]; inrun = True
        if not m and inrun:
            out.append((start, r[i - 1])); inrun = False
    if inrun:
        out.append((start, r[-1]))
    return out
