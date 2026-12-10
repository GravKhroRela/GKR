"""1121 V -- core: GKR law, sheet formula, Freeman disc, central-density integral.
Law (article v26): g = g_b + q, V'(q) = g_b, V'(q) = 2q[(1-q/a0)^(-1/2) - 1], a0 = 1.132e-10 m/s^2.
nu(g) = 1 + V'^-1(g)/g.  Units: kpc, km/s, Msun.  Inverse imported from the 1120 V solver."""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1120/V")
import numpy as np
import warnings; warnings.filterwarnings('ignore')
from scipy.special import i0, i1, k0, k1
from v1120_solver import Vp_inv, Vp, A0, G, PC2

SIG_M = A0 / (2 * np.pi * G) / PC2          # a0/2piG in Msun/pc^2 (129.3)


def q_exact(g):
    """V'^-1 by bisection (no regularisation), for analytic checks."""
    g = np.atleast_1d(np.asarray(g, float))
    s = g / A0
    lo = np.zeros_like(s); hi = np.ones_like(s) * (1 - 1e-15)
    for _ in range(80):
        m = 0.5 * (lo + hi)
        f = 2 * m * ((1 - m) ** -0.5 - 1) - s
        lo = np.where(f < 0, m, lo); hi = np.where(f < 0, hi, m)
    return 0.5 * (lo + hi) * A0


def nu(g):
    g = np.maximum(np.asarray(g, float), 1e-30)
    return 1 + Vp_inv(g) / g


def law(gb):
    return np.asarray(gb) * nu(gb)


def delta_sheet_xy(x, y):
    """Sheet formula with x = g_bR/a0, y = 2 pi G Sigma_disc / g_bR."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    return np.log10(nu(A0 * x * np.sqrt(1 + y ** 2)) / nu(A0 * x))


def delta_sheet(gbR, Sig):
    """gbR in (km/s)^2/kpc, Sig in Msun/pc^2 (thin-disc part only)."""
    W = np.hypot(gbR, 2 * np.pi * G * Sig * PC2)
    return np.log10(nu(W) / nu(gbR))


def freeman_B(u):
    """I0K0 - I1K1 at u = R/(2 Rd)."""
    u = np.asarray(u, float)
    return i0(u) * k0(u) - i1(u) * k1(u)


def freeman_xy(r, S0_over_SM):
    """exponential thin disc: g_bR/(2 pi G Sigma0) = u B(u);  y = e^{-2u}/(u B(u))."""
    u = np.asarray(r, float) / 2
    uB = u * freeman_B(u)
    x = S0_over_SM * uB
    y = np.exp(-2 * u) / uB
    return x, y


def S_central(Y, n=4000):
    """Sigma_D^0/Sigma_M = int_0^Y nu(a0 Y') dY'  (axis theorem)."""
    Y = float(Y)
    t = np.linspace(0, 1, n + 1)[1:]
    yy = Y * t ** 2                          # substitution handles Y'^-1/2
    f = nu(A0 * yy) * 2 * t * Y
    return np.trapezoid(np.concatenate([[2 * np.sqrt(Y)], f]), np.concatenate([[0], t]))
