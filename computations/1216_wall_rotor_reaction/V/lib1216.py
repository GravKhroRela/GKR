"""Dossier 1216 - verifier V. Unified radial energy: state field u(r) + supported charge with its own field.

Units: kpc, km/s, Msun; energy densities in Msun (km/s)^2 / kpc^3.
Energy (spherical, static, kappa = 0), per unit volume:
    e = K_u u'^2/2 + Pi(lam) - lam sig*^2 rho + [lam V(q) - (1-lam)^2 q^2/2 - g_b q]/4piG + rho-independent
with lam = sin^2(pi u/2), q = G M(r)/r^2 (own field of the labelled charge), V = U1 - q^2/2.
Relative to lam = 0 this is exactly the article's selection energy
    E(lam) = lam[(U1+q^2/2)/4piG - rho sig*^2] + Pi(lam) - lam^2 q^2/8piG,
so nothing is counted twice: the Newtonian self-energy -q^2/8piG and cross term -g_b q/4piG are lam-independent.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp

G = 4.30091e-6
FOURPIG = 4 * np.pi * G
A0 = 1.132e-10 * 3.0857e19 / 1e6           # (km/s)^2/kpc  = 3493
SIGS = 248.0
J_PER_M3 = 1.98847e30 * 1e6 / 3.0857e19**3  # 1 Msun (km/s)^2/kpc^3 in J/m^3
J_PER_M = 1.98847e30 * 1e6 / 3.0857e19      # 1 Msun (km/s)^2/kpc in J/m
D = 3.45105e-15 / J_PER_M3                  # expansion cost, author's value
KU = 4e29 / J_PER_M                         # state-field stiffness
ELL = np.sqrt(KU / D) / np.pi               # author's decay length (111.06 kpc)
H0 = 67.4
RHOCRIT = 2.775e11 * (H0 / 100)**2 / 1e9
RHOBAR = 0.26 * RHOCRIT


def Pi(l):  return D * l / (1 + l)
def dPi(l): return D / (1 + l)**2


def s_of(p): return np.sqrt(np.clip(1 - p / A0, 1e-300, None))
def V(p):
    s = s_of(p); return A0**2 * (1 - s)**3 * (5 / 3 + s)
def dV(p):
    s = s_of(p); return 2 * p * (1 / s - 1)
def d2V(p):
    s = s_of(p); return 1 / s + 1 / s**3 - 2
def U1(p): return 0.5 * p**2 + V(p)
def U1_article(p):                          # article eq.: p^2[4(2+s)/(3(1+s)^2) - 1/2]
    s = s_of(p); return p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)


def U1_star(g):
    """co-energy max_p [p g - U1(p)] (energy the vacuum can supply in a field g)."""
    g = float(g)
    p = brentq(lambda p: p + dV(p) - g, 0.0, A0 * (1 - 1e-14))
    return p * g - U1(p)


# ---- local energy pieces (relative to lam = 0) -------------------------------------------------
def phi(l, q, rho):          # selection energy E(lam) at given charge
    return Pi(l) - l * SIGS**2 * rho + (l * V(q) + (2 * l - l**2) * q**2 / 2) / FOURPIG
def phi_l(l, q, rho):        # force conjugate to activity: Pi' - S + P_q
    return dPi(l) - SIGS**2 * rho + Pq(l, q)
def Pq(l, q):                # own-field part of the conjugate force, = [U1 + (1-2lam) q^2/2]/4piG >= V/4piG
    return (V(q) + (1 - l) * q**2) / FOURPIG
def phi_q(l, q):
    return (l * dV(q) + (2 * l - l**2) * q) / FOURPIG


# ---- baryons ---------------------------------------------------------------------------------
class Hernquist:
    def __init__(self, Mb, ab):
        self.Mb, self.ab = Mb, ab
    def gb(self, r):
        return G * self.Mb / (np.asarray(r, float) + self.ab)**2


def q_law(g):
    return brentq(lambda q: dV(q) - g, 0.0, A0 * (1 - 1e-15), xtol=1e-14, rtol=1e-13)


# ---- author's plane profile, mapped so that u'(0) = 0 -----------------------------------------
class PlaneProfile:
    """x(zeta) solves dx/dzeta = -x(1-x)/(ell sqrt(1+x)), x(0) = 1/2 (R498);  zeta = (r^2 - R^2)/(2R)."""
    def __init__(self, Rh, ell):
        self.Rh, self.ell = Rh, ell
        xs = np.concatenate([np.geomspace(1e-13, 0.5, 4000)[:-1], 1 - np.geomspace(0.5, 1e-13, 4000)])
        # zeta(x) = -ell int_{1/2}^{x} sqrt(1+t)/(t(1-t)) dt ; closed form via substitution w = sqrt(1+t)
        w = np.sqrt(1 + xs)
        F = lambda w: np.log(np.abs((w - 1) / (w + 1))) + np.sqrt(2) * np.log(np.abs((np.sqrt(2) + w) / (np.sqrt(2) - w)))
        # d/dt of F(sqrt(1+t)): check numerically in v1
        self._F = F
        z = -ell * (F(w) - F(np.sqrt(1.5)))
        self.z, self.xs = z[::-1], xs[::-1]          # increasing zeta
    def x_of_zeta(self, z):
        z = np.asarray(z, float)
        lo, hi = self.z[0], self.z[-1]
        x = np.interp(np.clip(z, lo, hi), self.z, self.xs)
        # analytic tails: x ~ exp(-z/ell) cold side, 1-x ~ exp(z/(sqrt2 ell)) active side
        x = np.where(z > hi, self.xs[-1] * np.exp(-(z - hi) / self.ell), x)
        x = np.where(z < lo, 1 - (1 - self.xs[0]) * np.exp((z - lo) / (np.sqrt(2) * self.ell)), x)
        return x
    def fields(self, r):
        """lam, u, u', u'' at r (analytic in x, chain rule in r)."""
        r = np.asarray(r, float)
        R, ell = self.Rh, self.ell
        z = (r**2 - R**2) / (2 * R)
        x = self.x_of_zeta(z)
        f = lambda x: -np.sqrt(x * (1 - x)) / (np.pi * ell * np.sqrt(1 + x))       # du/dzeta
        dxdz = -x * (1 - x) / (ell * np.sqrt(1 + x))
        h = 1e-7
        fp = (f(np.clip(x + h, 0, 1)) - f(np.clip(x - h, 0, 1))) / (2 * h)
        up = f(x) * r / R
        upp = fp * dxdz * (r / R)**2 + f(x) / R
        u = 2 / np.pi * np.arcsin(np.sqrt(x))
        return x, u, up, upp


def lam_u(x):                # d lam / d u
    return np.pi * np.sqrt(np.clip(x * (1 - x), 0, None))
