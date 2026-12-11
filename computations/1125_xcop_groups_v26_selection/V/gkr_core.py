"""Core GKR v26 definitions (independent implementation by V)."""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6          # kpc (km/s)^2 / Msun
A0 = 3493.0             # (km/s)^2 / kpc
SIG = 248.0             # km/s
H0 = 0.07               # km/s/kpc (h = 0.7)
RHO_CRIT0 = 3 * H0**2 / (8 * np.pi * G)   # Msun/kpc^3
RHO_C_BAR = 0.26 * RHO_CRIT0
PEN_NAISS = 25.1 * RHO_C_BAR * SIG**2
PEN_COEX = 12.6 * RHO_C_BAR * SIG**2
PEN_RET = 6.3 * RHO_C_BAR * SIG**2
FPG = 4 * np.pi * G


def U1(p):
    p = np.asarray(p, float)
    out = np.full(p.shape, np.inf)
    ok = p <= A0
    s = np.sqrt(1 - p[ok] / A0)
    out[ok] = p[ok]**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)
    return out


def Vp(q):
    return 2 * q * ((1 - q / A0)**-0.5 - 1)


def Vpp(q):
    x = q / A0
    return 2 * ((1 - x)**-0.5 - 1) + q / A0 * (1 - x)**-1.5


def q_phantom(gb):
    gb = np.atleast_1d(np.asarray(gb, float))
    out = np.empty_like(gb)
    for i, g in enumerate(gb):
        if g <= 0:
            out[i] = 0.0
            continue
        out[i] = brentq(lambda q: Vp(q) - g, 0.0, A0 * (1 - 1e-15), xtol=1e-14, rtol=1e-13, maxiter=500)
    return out


def rho_phantom(r, q, gb, rho_b):
    """(1/4piG r^2) d(r^2 q)/dr with dq/dr = (dg_b/dr)/V''(q), dg_b/dr = 4piG rho_b - 2 g_b/r."""
    dgb = FPG * rho_b - 2 * gb / r
    dq = dgb / Vpp(q)
    return (2 * q / r + dq) / FPG


def Ep0(q, rho):
    """E'(0), non-polarisable stability, birth penalty."""
    return (U1(q) + q**2 / 2) / FPG - rho * SIG**2 + PEN_NAISS


def Ep1(q, rho):
    """E'(1), polarised stability, return penalty."""
    return (U1(q) - q**2 / 2) / FPG - rho * SIG**2 + PEN_RET


def Delta(q, rho):
    return U1(q) / FPG - rho * SIG**2 + PEN_COEX


# ---------- mass models ----------
def m_nfw(x):
    return np.log(1 + x) - x / (1 + x)


class NFW:
    def __init__(self, Mref, rref, c_ref):
        self.rs = rref / c_ref
        self.norm = Mref / m_nfw(c_ref)   # = 4 pi rho_s rs^3

    def M(self, r):
        return self.norm * m_nfw(r / self.rs)

    def rho(self, r):
        x = r / self.rs
        return self.norm / (4 * np.pi * self.rs**3) / (x * (1 + x)**2)

    def r_delta(self, delta, rhoc=RHO_CRIT0):
        f = lambda r: self.M(r) / (4 / 3 * np.pi * r**3) - delta * rhoc
        return brentq(f, 1e-3 * self.rs, 1e3 * self.rs)


def hern_M(r, M, a):
    return M * r**2 / (r + a)**2


def hern_rho(r, M, a):
    return M * a / (2 * np.pi * r * (r + a)**3)


RE_TO_A = 1.0 / 1.8153  # Hernquist: R_e = 1.8153 a
