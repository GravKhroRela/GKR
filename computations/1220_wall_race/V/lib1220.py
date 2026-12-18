"""Dossier 1220 - verifier V. Own implementation (constants re-derived; cross-checked against lib1216/lib1217 in v0).

Units: kpc, km/s, Msun, Gyr where stated. Pressures in Msun (km/s)^2/kpc^3, printed in units of PI0.
Rotor law: U1(p) = p^2/2 + V(p), V(p) = a0^2 (1-s)^3 (5/3 + s), s = sqrt(1 - p/a0).
Selection (article v27, annex 'Selection des phases'), host field q of the labelled charge:
    E(lam) = lam[(U1(q) + q^2/2)/4piG - sig*^2 rho] + Pi(lam) - lam^2 q^2/8piG,  Pi = PI0 lam/(1+lam), PI0 ~ H^2
    birth       E'(0) = 0 : sig*^2 rho = PI0   + [U1 + q^2/2]/4piG
    coexistence E(1)  = 0 : sig*^2 rho = PI0/2 + U1/4piG
    return      E'(1) = 0 : sig*^2 rho = PI0/4 + V/4piG
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad, solve_ivp

G = 4.30091e-6                       # kpc (km/s)^2/Msun
FOURPIG = 4 * np.pi * G
KPC_M, MSUN = 3.0857e19, 1.98847e30
UNIT_P = MSUN * 1e6 / KPC_M**3       # J/m^3 per Msun (km/s)^2/kpc^3
A0 = 1.132e-10 * KPC_M / 1e6         # 3493 (km/s)^2/kpc
SIGS = 248.0
C_KMS = 2.998e5
PI0 = 3.45105e-15 / UNIT_P           # 5.10e7
KU = 4e29 / (MSUN * 1e6 / KPC_M)     # 6.2e12 Msun (km/s)^2/kpc
GYR = 0.97779                        # 1 kpc/(km/s) in Gyr
H0 = 67.4; h = H0 / 100
OM, OL, FB = 0.315, 0.685, 0.157
RHOCRIT0 = 2.775e11 * h**2 / 1e9     # Msun/kpc^3
RHOBAR_C = PI0 / (25.1 * SIGS**2)    # mean charge density implied by the birth threshold (= 0.262 rho_crit)
H0_GYR = H0 / 977.79                 # 1/Gyr


def Ez(z): return np.sqrt(OM * (1 + z)**3 + OL)


# ---- rotor law -------------------------------------------------------------------------------
def s_of(p): return np.sqrt(np.clip(1 - np.asarray(p, float) / A0, 1e-300, None))
def V(p):
    s = s_of(p); return A0**2 * (1 - s)**3 * (5 / 3 + s)
def dV(p):
    s = s_of(p); return 2 * np.asarray(p, float) * (1 / s - 1)
def U1(p): return 0.5 * np.asarray(p, float)**2 + V(p)
def Pi(l, z=0.0): return PI0 * Ez(z)**2 * l / (1 + l)


def q_law(g):
    g = float(g)
    if g <= 0: return 0.0
    return brentq(lambda q: dV(q) - g, 0.0, A0 * (1 - 1e-15), xtol=1e-13, rtol=1e-13)
q_law_v = np.vectorize(q_law)


# ---- thresholds (charge density) ---------------------------------------------------------------
def rho_birth(q, z=0.0):  return (PI0 * Ez(z)**2 + (U1(q) + q**2 / 2) / FOURPIG) / SIGS**2
def rho_coex(q, z=0.0):   return (PI0 * Ez(z)**2 / 2 + U1(q) / FOURPIG) / SIGS**2
def rho_ret(q, z=0.0):    return (PI0 * Ez(z)**2 / 4 + V(q) / FOURPIG) / SIGS**2


# ---- baryons and law (as 1215-1217) -------------------------------------------------------------
class Galaxy:
    def __init__(self, Mb=6e10, ab=3.0, rex=180.0, name="MW"):
        self.Mb, self.ab, self.rex, self.name = Mb, ab, rex, name
        self.Vf = (G * Mb * A0)**0.25
        self.Mc = self.Mlaw(rex)
    def Mbar(self, r): r = np.asarray(r, float); return self.Mb * r**2 / (r + self.ab)**2
    def gb(self, r): return G * self.Mbar(r) / np.asarray(r, float)**2
    def Mlaw(self, r):
        r = np.asarray(r, float); return r**2 * q_law_v(self.gb(r)) / G
    def rho_law(self, r, eps=1e-4):
        r = np.asarray(r, float)
        return (self.Mlaw(r * (1 + eps)) - self.Mlaw(r * (1 - eps))) / (2 * eps * r) / (4 * np.pi * r**2)


SAMPLE = [Galaxy(3e9, 1.0, 107.0, "Mb=3e9"), Galaxy(3e10, 2.0, 137.0, "Mb=3e10"),
          Galaxy(6e10, 3.0, 180.0, "MW 6e10"), Galaxy(1e11, 4.0, 254.0, "Mb=1e11")]


# ---- inherited halo: NFW with Dutton & Maccio 2014 c200(M, z) --------------------------------------
def c_DM14(M200, z=0.0):
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * z**1.21)
    b = -0.101 + 0.026 * z
    return 10**(a + b * np.log10(M200 * h / 1e12))


def rhocrit(z): return RHOCRIT0 * Ez(z)**2


class NFW:
    def __init__(self, M200, z=0.0, c=None):
        self.M200, self.z = M200, z
        self.c = c_DM14(M200, z) if c is None else c
        self.R200 = (3 * M200 / (4 * np.pi * 200 * rhocrit(z)))**(1 / 3)
        self.rs = self.R200 / self.c
        self.mc = np.log1p(self.c) - self.c / (1 + self.c)
        self.rhos = M200 / (4 * np.pi * self.rs**3 * self.mc)
    def rho(self, r):
        x = np.asarray(r, float) / self.rs; return self.rhos / (x * (1 + x)**2)
    def M(self, r):
        x = np.asarray(r, float) / self.rs; return 4 * np.pi * self.rhos * self.rs**3 * (np.log1p(x) - x / (1 + x))
    def rho_c(self, r): return (1 - FB) * self.rho(r)
    def M_c(self, r): return (1 - FB) * self.M(r)


# ---- accretion history: Fakhouri, Ma & Boylan-Kolchin 2010 eq. 2 (mean and median) ------------------
def Mdot_F10(M, z, kind="mean"):
    """total mass accretion rate in Msun/Gyr"""
    if kind == "mean":
        return 46.1e9 * (M / 1e12)**1.1 * (1 + 1.11 * z) * Ez(z)
    return 25.3e9 * (M / 1e12)**1.1 * (1 + 1.65 * z) * Ez(z)


def lookback_t(z):
    return quad(lambda x: 1 / ((1 + x) * Ez(x)), 0, z)[0] / H0_GYR


def mah(M0, zs, kind="mean"):
    """M(z) integrating dM/dz = -Mdot / ((1+z) H(z)) from M(0) = M0."""
    f = lambda z, M: [-Mdot_F10(M[0], z, kind) / ((1 + z) * Ez(z) * H0_GYR)]
    sol = solve_ivp(f, [0, max(zs)], [M0], t_eval=np.sort(zs), rtol=1e-9, atol=1.0)
    out = dict(zip(sol.t, sol.y[0]))
    return np.array([out[z] for z in zs])


# ---- wall pressure from the 1216 identity, quintic step outside a shell at the charge edge R ----------
def F_wall(gal, R, Mc, w, n=4000):
    """Net inward pressure on (wall + edge shell) for lam = 1 on r <= R (law below R, swept shell Mc - Mlaw(R) at R),
    quintic step R -> R + w.  F = Pi(1) + B + C - Jc (1216). w -> 0 gives the 1215 thin-wall formula + 2 gamma/R.
    Returns F, B, C, Jc."""
    qL = q_law(gal.gb(R)) if Mc > gal.Mlaw(R) else G * Mc / R**2
    qb = G * Mc / R**2
    gb = gal.gb(R)
    Jc = (V(qb) - V(qL) - gb * (qb - qL)) / FOURPIG
    if w <= 0:
        return Pi(1.0) + U1(qb) / FOURPIG - Jc, 0.0, U1(qb) / FOURPIG, Jc
    t = (np.arange(n) + 0.5) / n
    r = R + w * t
    s_p = 30 * t**2 * (1 - t)**2 / w
    u = 1 - t**3 * (10 - 15 * t + 6 * t**2)
    lam = np.sin(np.pi * u / 2)**2
    q = G * Mc / r**2
    dr = w / n
    B = np.sum(2 * KU * s_p**2 / r) * dr
    C = np.sum((2 * q / r) * ((1 - lam) * dV(q) + (1 - lam)**2 * q) / FOURPIG) * dr + U1(G * Mc / (R + w)**2) / FOURPIG
    return Pi(1.0) + B + C - Jc, B, C, Jc


def Fv(v):
    """momentum given to the wall per unit mass flux of dust entering the latent step at relative speed v."""
    v = np.asarray(v, float)
    return v * (np.sqrt(v**2 + 2 * SIGS**2) - v)
