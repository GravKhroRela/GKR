"""Core of V_1211: deformed v26 law  eps*x + Vp(x) = y,  x = q/a0, y = g_b/a0.

Vp(x) = 2 x [ (1 - x)^(-1/2) - 1 ]   (0 <= x < 1)
Observed acceleration (units of a0): g = y + x.
Written independently by V (dossier 1211); E/ was never read.
"""
import numpy as np

A0_SI = 1.132e-10                 # m/s^2
KPC_M = 3.0856775814913673e19     # m
KMS2_PER_KPC_SI = 1e6 / KPC_M     # (km/s)^2/kpc in m/s^2
A0_KPC = A0_SI / KMS2_PER_KPC_SI  # a0 in (km/s)^2/kpc  (~3493)
G_KPC = 4.30091e-6                # kpc (km/s)^2 / Msun


def vprime(x):
    s = np.sqrt(1.0 - x)
    return 2.0 * x * (1.0 / s - 1.0)


def h_of_s(s, eps):
    """eps*x + Vp(x) written with s = sqrt(1-x) (stable near x -> 1)."""
    x = 1.0 - s * s
    return eps * x + 2.0 * x * (1.0 - s) / s


def s_branch_start(eps):
    """Largest s on the physical (increasing in x) branch.
    eps >= 0 : s = 1 (x = 0).  eps < 0 : x0 where eps + 2(1/s-1) = 0, s0 = 1/(1+|eps|/2)."""
    return 1.0 if eps >= 0 else 1.0 / (1.0 - eps / 2.0)


def solve_x(y, eps, n_iter=200):
    """Vectorised bisection in s for the stable root x(y) of eps*x + Vp(x) = y, y >= 0.
    For eps < 0 and y -> 0 the root tends to the spontaneous value x* = 1 - s0^2 (> 0)."""
    y = np.asarray(y, dtype=float)
    s_hi = np.full(y.shape, s_branch_start(eps))   # h(s_hi) <= y  (h=0 there)
    s_lo = np.full(y.shape, 1e-300)                 # h(s_lo) = +inf > y
    for _ in range(n_iter):
        s_mid = 0.5 * (s_lo + s_hi)
        hm = h_of_s(s_mid, eps)
        above = hm > y        # root at larger s
        s_lo = np.where(above, s_mid, s_lo)
        s_hi = np.where(above, s_hi, s_mid)
        if np.all(s_hi - s_lo < 1e-15 * np.maximum(s_hi, 1e-300)):
            break
    s = 0.5 * (s_lo + s_hi)
    return 1.0 - s * s


def dx_dy(x, eps):
    s = np.sqrt(1.0 - x)
    return 1.0 / (eps + 2.0 * (1.0 / s - 1.0) + x / s ** 3)


class LawTable:
    """log10(g/a0) as a function of log10(y) on a fine grid, for a set of eps values."""

    def __init__(self, eps_grid, logy_min=-8.0, logy_max=3.5, n=6001):
        self.eps = np.asarray(eps_grid, float)
        self.logy = np.linspace(logy_min, logy_max, n)
        y = 10 ** self.logy
        self.logg = np.empty((len(self.eps), n))
        for i, e in enumerate(self.eps):
            x = solve_x(y, e)
            self.logg[i] = np.log10(y + x)

    def logg_of(self, i_eps, logy):
        return np.interp(logy, self.logy, self.logg[i_eps])


def h_of_x(x, eps):
    """eps*x + Vp(x) accurate for tiny x (expm1/log1p)."""
    return eps * x + 2.0 * x * np.expm1(-0.5 * np.log1p(-x))


def solve_x_log(y, eps, n_iter=120):
    """Same root as solve_x, bisection in log x (accurate down to y ~ 1e-300)."""
    y = np.asarray(y, dtype=float)
    lo0 = np.log(1.0 - s_branch_start(eps) ** 2) if eps < 0 else np.log(1e-300)
    lo = np.full(y.shape, lo0)
    hi = np.full(y.shape, np.log1p(-1e-15))
    for _ in range(n_iter):
        mid = 0.5 * (lo + hi)
        above = h_of_x(np.exp(mid), eps) > y
        hi = np.where(above, mid, hi)
        lo = np.where(above, lo, mid)
    return np.exp(0.5 * (lo + hi))
