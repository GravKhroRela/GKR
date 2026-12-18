"""Dossier 1217 - verifier V. Hot, unlabelled, collisionless charge component next to a polarised domain.

Own implementation (constants re-derived, cross-checked against lib1216 in v0).
Units: kpc, km/s, Msun; pressures / energy densities in Msun (km/s)^2 / kpc^3; printed in units of Pi0 (= D of 1216).
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad, cumulative_trapezoid
from scipy.special import erfc, gammaincc

G = 4.30091e-6                      # kpc (km/s)^2 / Msun
FOURPIG = 4 * np.pi * G
KPC_M = 3.0857e19
MSUN = 1.98847e30
A0 = 1.132e-10 * KPC_M / 1e6        # (km/s)^2/kpc
SIGS = 248.0                        # km/s
UNIT_P = MSUN * 1e6 / KPC_M**3      # J/m^3 per Msun (km/s)^2/kpc^3
PI0 = 3.45105e-15 / UNIT_P          # expansion-penalty scale, (P/2) lam_kh 9H^2/c^2
KU = 4e29 / (MSUN * 1e6 / KPC_M)    # state-field stiffness in Msun (km/s)^2/kpc
H0 = 67.4
h = H0 / 100
RHOCRIT = 2.775e11 * h**2 / 1e9     # Msun/kpc^3
OM, OL, FB = 0.315, 0.685, 0.157
RHOBAR = OM * RHOCRIT               # mean matter density (charge+baryons) -- note 1216 used 0.26
KPC_PER_KMS_GYR = 1.0227            # 1 km/s = 1.0227 kpc/Gyr


def Pi(l):  return PI0 * l / (1 + l)
def dPi(l): return PI0 / (1 + l)**2


# ---- rotor law ------------------------------------------------------------------------------
def s_of(p): return np.sqrt(np.clip(1 - p / A0, 1e-300, None))
def calV(p):
    s = s_of(p); return A0**2 * (1 - s)**3 * (5 / 3 + s)
def dcalV(p):
    s = s_of(p); return 2 * p * (1 / s - 1)
def U1(p): return 0.5 * p**2 + calV(p)
def Pq(l, q): return (calV(q) + (1 - l) * q**2) / FOURPIG


def q_law(gN):
    gN = float(gN)
    if gN <= 0: return 0.0
    if gN >= dcalV(A0 * (1 - 1e-15)): return A0 * (1 - 1e-15)   # saturated (strong field), only reached in absurd cases
    return brentq(lambda q: dcalV(q) - gN, 0.0, A0 * (1 - 1e-15), xtol=1e-14, rtol=1e-13)
q_law_v = np.vectorize(q_law)


# ---- baryons (as in 1215/1216) ---------------------------------------------------------------
MB, AB = 6e10, 3.0
def gb(r): return G * MB / (np.asarray(r, float) + AB)**2
def Mb(r): r = np.asarray(r, float); return MB * r**2 / (r + AB)**2

REX = 180.0
N_INV = REX**2 * q_law(gb(REX)) / G          # labelled inventory = law charge at r_ex (1216)


# ---- inherited halo: NFW, Dutton & Maccio 2014 (z = 0, NFW, M200c): log10 c = 0.905 - 0.101 log10(M/1e12 h^-1)
def c_DM14(M200):
    return 10**(0.905 - 0.101 * np.log10(M200 * h / 1e12))


class NFW:
    def __init__(self, M200, c=None, fdm=1 - FB):
        self.M200 = M200
        self.c = c_DM14(M200) if c is None else c
        self.R200 = (3 * M200 / (4 * np.pi * 200 * RHOCRIT))**(1 / 3)
        self.rs = self.R200 / self.c
        m = lambda x: np.log1p(x) - x / (1 + x)
        self._m = m
        self.rhos = M200 / (4 * np.pi * self.rs**3 * m(self.c))
        self.fdm = fdm                 # charge = dark fraction of the inherited halo
    def rho(self, r):                  # total (charge + baryons of the inherited halo)
        x = np.asarray(r, float) / self.rs; return self.rhos / (x * (1 + x)**2)
    def M(self, r):
        return 4 * np.pi * self.rhos * self.rs**3 * self._m(np.asarray(r, float) / self.rs)
    def rho_c(self, r): return self.fdm * self.rho(r)
    def M_c(self, r): return self.fdm * self.M(r)

    def sigr2(self, r, beta=0.0, rmax=2e4):
        """Jeans radial dispersion of the inherited halo (constant beta) in its own Newtonian field
        (NFW total mass; the 6e10 baryons are inside it), sigma_r^2 = r^{-2b}/rho int_r^inf rho r'^{2b} G M/r'^2 dr'."""
        r = float(r)
        f = lambda t: self.rho(t) * t**(2 * beta) * G * self.M(t) / t**2
        I = quad(f, r, rmax, limit=400)[0] + quad(f, rmax, 50 * rmax, limit=200)[0]
        return I / (self.rho(r) * r**(2 * beta))


# ---- law field inside a domain (labelled charge at the law to r_ex, then Newtonian) -----------
def law_field(r, extra_gN=None):
    """total field g(r) [(km/s)^2/kpc] felt by test matter with labelled charge N_INV at the law.
    extra_gN: additional unsupported Newtonian field (hot component) added to g_b on the 'baryon' side."""
    r = np.asarray(r, float)
    gN = gb(r) + (0 if extra_gN is None else extra_gN)
    q = q_law_v(gN)
    M = r**2 * q / G
    q = np.where(M <= N_INV, q, G * N_INV / r**2)
    return gN + q, q


def potential(r, g):
    """Phi(r) - Phi(r[-1]) from g on grid r (Phi increasing outward)."""
    phi = cumulative_trapezoid(g, r, initial=0.0)
    return phi - phi[-1]


# ---- 1216 wall family: lam = 1 for r < r0, quintic step of width w ---------------------------
def step(r, r0, w):
    t = np.clip((np.asarray(r, float) - r0) / w, 0, 1)
    s = t**3 * (10 - 15 * t + 6 * t**2)
    sp = 30 * t**2 * (1 - t)**2 / w
    u = 1 - s
    lam = np.sin(np.pi * u / 2)**2
    lamp = -(np.pi / 2) * np.sin(np.pi * u) * sp
    return lam, lamp


# F of 1216 (v3_flat_core_out.txt), units of Pi0, for walls at/after r_ex
F1216 = {(180, 25): 76.37, (180, 100): 17.31, (180, 300): 4.44, (180, 600): 1.83,
         (250, 25): 54.54, (250, 100): 12.69, (250, 300): 3.60, (250, 600): 1.63}


# ---- collisionless kinetics: untrapped orbits fed by an exterior Maxwellian -------------------
def untrapped_factor(y, a):
    """n(r)/n_ref for an exterior isotropic Maxwellian f ~ exp(-E/s^2) feeding only orbits that reach R_ref.
    y = [Psi(R_ref) - Psi(r)]/s^2 >= 0, a = 1 - r^2/R_ref^2. Condition v_r^2 + a v_t^2 >= 2 Delta.
    Returns e^y * P[z^2 + a T >= 2y], z ~ N(0,1), T ~ Exp(mean 2)."""
    if y <= 0: return 1.0  # (r outside or level) treat as free
    if a < 1e-12:
        return np.exp(y) * erfc(np.sqrt(y))
    # P = int_0^inf (1/2) e^{-T/2} P[z^2 >= 2y - aT] dT ; split at T* = 2y/a
    Ts = 2 * y / a
    def integrand(T):  # times e^y, done inside to avoid overflow
        c = 2 * y - a * T
        return 0.5 * np.exp(y - T / 2) * erfc(np.sqrt(c / 2))
    I1 = quad(integrand, 0, Ts, limit=200)[0]
    I2 = np.exp(y - Ts / 2)       # P[z^2 >= neg] = 1
    return I1 + I2


def Gplanar(x):
    """normal momentum flux inside / outside for a planar step of depth x = sig*^2/s^2, untrapped Maxwellian (both directions)."""
    f = lambda t: np.sqrt(t**2 + 2 * x) * t * np.exp(-t**2 / 2)
    return np.sqrt(2 / np.pi) * quad(f, 0, np.inf)[0]
