"""Dossier 1142 - verifier V. Inventory (re-used from 1104/V halo.py and 1102/V core.py, read-only import),
hot CGM (beta profile, programme choice of 882), Mistele+2024 lensing data ('All'), models and chi2."""
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, "/home/claude/gkr/dossier_1102/V"); sys.path.insert(0, "/home/claude/gkr/dossier_1104/V")
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
import halo as H
from core import G, A0, U1, law_q, RHOBAR, SIGS

FB = 0.0493 / 0.315            # cosmic baryon fraction
BETA = 0.45                    # CGM beta profile (programme, 882)

class Inv:
    """Kravtsov-2018 M200c (x fac), Dutton-Maccio c200, charge = 0.84 NFW, wall at 12.55 rhobar; optional hot CGM."""
    def __init__(self, Mb, fac=1.0, fcgm=0.0, M200=None):
        self.Mb, self.fac, self.fcgm = Mb, fac, fcgm
        self.M200 = fac * H.M200_of_Mb(Mb) if M200 is None else M200
        self.c = H.c200_DM14(self.M200)
        self.R200 = (3 * self.M200 / (4 * np.pi * 200 * H.RHOCRIT))**(1 / 3)
        self.rs = self.R200 / self.c
        m = lambda x: np.log(1 + x) - x / (1 + x)
        self.rhos = self.M200 / (4 * np.pi * self.rs**3 * m(self.c))
        self.a = 2.0 * (Mb / 1e10)**0.3
        self.Rw = brentq(lambda r: self.rho_c(r) - 12.55 * RHOBAR, self.rs, 100 * self.R200)
        self.Mdom = self.Mc(self.Rw)
        # CGM: M_gas = fcgm * f_b * M200 inside R200, beta profile r_c = 0.1 R200, nothing beyond R200
        # the gas mass is an observable (SZ): tied to the x1 (Kravtsov) halo, not rescaled with fac
        M200r = H.M200_of_Mb(Mb); self.R200g = (3 * M200r / (4 * np.pi * 200 * H.RHOCRIT))**(1 / 3)
        self.rc = 0.1 * self.R200g
        xx = np.linspace(0, self.R200g / self.rc, 4001)
        f = (1 + xx**2)**(-1.5 * BETA) * xx**2
        self._xx = xx; self._cum = np.concatenate([[0], np.cumsum(0.5 * np.diff(xx) * (f[1:] + f[:-1]))])
        self.Mcgm_tot = fcgm * FB * M200r
        self.rex = brentq(lambda r: self.Mlaw(r) - self.Mdom, 0.5, 1e5)
    def rho_c(self, r):
        x = np.asarray(r) / self.rs
        return H.FC * self.rhos / (x * (1 + x)**2)
    def Mc(self, r):
        x = np.asarray(r) / self.rs
        return H.FC * 4 * np.pi * self.rhos * self.rs**3 * (np.log(1 + x) - x / (1 + x))
    def Mbar(self, r):
        r = np.asarray(r, float)
        cg = self.Mcgm_tot * np.interp(np.minimum(r, self.R200g) / self.rc, self._xx, self._cum) / self._cum[-1]
        return self.Mb * r**2 / (r + self.a)**2 + cg
    def Mlaw(self, r):
        r = np.atleast_1d(np.asarray(r, float))
        out = r**2 * law_q(G * self.Mbar(r) / r**2) / G
        return out if out.size > 1 else out[0]
    def V(self, r, model):
        """model 'law': law everywhere; 'ex': law to r_ex then Newtonian with all the domain charge."""
        Ml = self.Mlaw(np.atleast_1d(r))
        Mch = Ml if model == "law" else np.minimum(Ml, self.Mdom)
        return np.sqrt(G * (self.Mbar(r) + Mch) / r)

# ---------------- Mistele+2024 Table 1, sample 'All'
def load_all(path="/home/claude/depot_gkr/data/web/mistele24_table1_mrt.txt"):
    rows = [l for l in open(path).read().splitlines() if l[:24].strip() == "All"]
    fld = lambda l, a, b: (float(l[a - 1:b]) if l[a - 1:b].strip() else np.nan)
    R = np.array([fld(l, 26, 32) for l in rows]); out = []
    for o in (34, 55, 76, 97):
        V = np.array([fld(l, o, o + 5) for l in rows]); es = np.array([fld(l, o + 7, o + 12) for l in rows])
        sy = np.array([fld(l, o + 14, o + 19) for l in rows])
        out.append((V, es, sy))
    return R, out

# programme inputs (882 protocol): bin baryonic masses, SZ hot-gas fractions, 2-halo bias
LMB = [10.2, 10.65, 10.95, 11.25]
FCGM = [0.30, 0.36, 0.52, 0.49]
BIAS = [0.3, 0.57, 0.95, 1.25]

# ---------------- covariance of the deprojected V_c (ported from the 881/882 V code: rings, nnls)
from scipy.optimize import nnls
def cov(R, V, sV, sy):
    n = len(R); e = np.concatenate([[R[0] / np.sqrt(R[1] / R[0])], np.sqrt(R[:-1] * R[1:]), [R[-1] * np.sqrt(R[-1] / R[-2])]])
    A = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            lo, hi = e[j], e[j + 1]
            if hi <= R[i]: continue
            A[i, j] = np.arcsin(min(1, R[i] / lo)) - np.arcsin(R[i] / hi)
        u = R[i] / e[-1]; A[i, -1] += e[-1] / R[i] * (1 - np.sqrt(1 - u * u))
    sg = 2 * V * sV / R; d, _ = nnls(A**2, sg**2); C = A @ np.diag(d) @ A.T; s = np.sqrt(np.diag(C))
    return C / np.outer(s, s) * np.outer(sV, sV) + np.diag(sy**2)

# ---------------- 2-halo (environment) term, ported from 882 V (EH98 no-wiggle, z = 0.2), as a variant
def make_genv():
    h = 0.674; Om = 0.315; Ob = 0.0493; ns = 0.965; s8 = 0.811; rhoc = 277.5 * h * h
    th = 2.7255 / 2.7; wm = Om * h * h; wb = Ob * h * h; fb = Ob / Om
    sMpc = 44.5 * np.log(9.83 / wm) / np.sqrt(1 + 10 * wb**0.75)
    aG = 1 - 0.328 * np.log(431 * wm) * fb + 0.38 * np.log(22.3 * wm) * fb * fb
    def Tk(k):
        Ge = Om * h * (aG + (1 - aG) / (1 + (0.43 * k * h * sMpc)**4)); q = k * th * th / Ge
        L = np.log(2 * np.e + 1.8 * q); C = 14.2 + 731 / (1 + 62.5 * q); return L / (L + C * q * q)
    kg = np.geomspace(1e-5, 2e3, 400001); P0 = kg**ns * Tk(kg)**2
    W = lambda x: 3 * (np.sin(x) - x * np.cos(x)) / x**3
    s2 = np.trapezoid(P0 * W(8 * kg)**2 * kg**3 / (2 * np.pi**2), np.log(kg)); P0 *= s8**2 / s2
    Ez = lambda a: np.sqrt(Om / a**3 + 1 - Om)
    Dg = lambda a: Ez(a) * quad(lambda x: 1 / (x * Ez(x))**3, 1e-8, a)[0]
    z = 0.2; D2 = (Dg(1 / (1 + z)) / Dg(1.0))**2
    rhom_SI = Om * rhoc * 1.989e30 / (3.0857e19)**3; Mpch = 3.0857e22 / h
    def genv(Rk, b):
        x = kg * (1 + z) * Rk / 1e3 * h
        I = np.trapezoid(D2 * P0 * (np.sin(x) / x - np.cos(x)) * kg, np.log(kg)) * Mpch**2
        g = 2 / np.pi * 6.674e-11 * b * rhom_SI * (1 + z) / (Rk * 3.0857e19) * I
        return g * Rk * 3.0857e19 / 1e6
    return genv
