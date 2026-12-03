"""V-832 : base (constantes, loi GKR, NFW, Jeans isotrope, Moster). Ecrit par V, E non lu."""
import numpy as np
from scipy.integrate import quad

G = 6.674e-11; MS = 1.989e30; KPC = 3.0857e19; MPC = 1e3 * KPC; CL = 2.998e8
A0 = 1.132e-10; B = 6 * A0
h = 0.674; H0 = 67.4e3 / MPC
OMC, OMM, OMB = 0.264, 0.315, 0.049
RHOC0 = 3 * H0**2 / (8 * np.pi * G)


def Dy(y):
    s = np.sqrt(1 + 9 * y * y)
    return y / (s + 3 * y)          # = y(sqrt(1+9y^2) - 3y)


def gN_of_y(y):
    return 2 * B * (y - Dy(y))


def y_of_gb(gb):
    gb = np.atleast_1d(np.asarray(gb, float))
    lo = np.full(gb.shape, -60.0); hi = np.full(gb.shape, 40.0)
    lg = np.log(np.maximum(gb, 1e-300))
    for _ in range(120):
        m = 0.5 * (lo + hi)
        f = np.log(gN_of_y(np.exp(m))) - lg
        hi = np.where(f > 0, m, hi); lo = np.where(f > 0, lo, m)
    return np.exp(0.5 * (lo + hi))


def g_loi(gb):
    y = y_of_gb(gb)
    return B * (2 * y - Dy(y))


def g_D(gb):
    return B * Dy(y_of_gb(gb))


def mnfw(x):
    return np.log1p(x) - x / (1 + x)


def logc_DM(M200):
    return 0.905 - 0.101 * np.log10(M200 * h / 1e12)


def R200_of(M200, rhoc=RHOC0):
    return (3 * M200 * MS / (4 * np.pi * 200 * rhoc))**(1 / 3)


def moster_Ms(M):
    x = M / 10**11.590
    return 2 * 0.0351 * M / (x**(-1.376) + x**0.608)


def moster_M200(Ms):
    lo, hi = 6.0, 20.0
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if moster_Ms(10**m) < Ms: lo = m
        else: hi = m
    return 10**(0.5 * (lo + hi))


class NFW:
    """NFW de masse M200 (Msun), concentration c ; r en m."""
    def __init__(self, M200, c, rhoc=RHOC0):
        self.M200 = M200; self.c = c
        self.R200 = R200_of(M200, rhoc); self.rs = self.R200 / c
        self.rhos = M200 * MS / (4 * np.pi * self.rs**3 * mnfw(c))

    def rho(self, r):
        x = r / self.rs
        return self.rhos / (x * (1 + x)**2)

    def M(self, r):
        return 4 * np.pi * self.rhos * self.rs**3 * mnfw(r / self.rs)

    def sigma(self, r):
        """dispersion 1D, Jeans isotrope, traceur NFW dans son propre potentiel"""
        x = np.atleast_1d(r / self.rs)
        return np.sqrt(4 * np.pi * G * self.rhos * self.rs**2 * x * (1 + x)**2 * Jint(x))


# J(x) = int_x^inf m(t)/(t^3 (1+t)^2) dt, tabulee
_xg = np.geomspace(1e-6, 1e4, 801)
_Jg = np.array([quad(lambda t: mnfw(t) / (t**3 * (1 + t)**2), x, np.inf, limit=400)[0] for x in _xg])


def Jint(x):
    return np.exp(np.interp(np.log(x), np.log(_xg), np.log(_Jg)))


def phi_from_g(r, gfun, rmax):
    """|Phi|(r) = int_r^rmax g dr + g(rmax) rmax (masse ponctuelle au-dela)"""
    r = np.atleast_1d(r)
    out = []
    for ri in r:
        t = np.geomspace(ri, rmax, 600)
        out.append(np.trapz(gfun(t) * t, np.log(t)) + gfun(np.array([rmax]))[0] * rmax)
    return np.array(out)
