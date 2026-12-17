"""Core routines for dossier 1192 (V): the law p(b), the candidate temperature
Theta = p^2 / (2 |dp/dr|), and the hydrostatic equilibrium of a charge at
sigma^2 = Theta(r) in full Newtonian gravity.

Units: kpc, km/s, Msun.  a0 = 1.132e-10 m/s^2.
"""
import numpy as np

G = 4.30091e-6                       # kpc (km/s)^2 / Msun
KPC_M = 3.0856776e19
A0_SI = 1.132e-10
A0 = A0_SI / (1e6 / KPC_M)           # (km/s)^2 / kpc  (~3493)


def law_t(b):
    """Solve V'(p) = b with V'(p) = 2p[(1-p)^(-1/2) - 1], b in units of a0.
    Work with t = 1 - s, s = sqrt(1-p):  b = 2 t^2 (2 - t) / (1 - t).
    Returns t (vectorised bisection, monotone increasing in t)."""
    shape = np.shape(b)
    b = np.atleast_1d(np.asarray(b, dtype=float))
    lo = np.zeros_like(b)
    hi = np.ones_like(b)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        f = 2.0 * mid**2 * (2.0 - mid) / (1.0 - mid) - b
        hi = np.where(f > 0, mid, hi)
        lo = np.where(f > 0, lo, mid)
    return (0.5 * (lo + hi)).reshape(shape)


def law_p(b):
    """Supplement p(b) in units of a0 (0 <= p < 1)."""
    t = law_t(b)
    return t * (2.0 - t)


def law_Vpp(b):
    """V''(p) at the solution, = 1/s^3 + 1/s - 2 = t (1 + s + 2 s^2) / s^3."""
    t = law_t(b)
    s = 1.0 - t
    return t * (1.0 + s + 2.0 * s**2) / s**3


class Baryons:
    """Spherical baryonic model: b(r) = g_b/a0 and db/dr (1/kpc)."""

    def __init__(self, kind, M, a=None):
        self.kind, self.M, self.a = kind, M, a
        self.GM = G * M

    def gb(self, r):
        r = np.asarray(r, dtype=float)
        if self.kind == "point":
            return self.GM / r**2
        if self.kind == "plummer":
            return self.GM * r / (r**2 + self.a**2) ** 1.5
        raise ValueError

    def dgb(self, r):
        r = np.asarray(r, dtype=float)
        if self.kind == "point":
            return -2.0 * self.GM / r**3
        if self.kind == "plummer":
            a2 = self.a**2
            return self.GM * (a2 - 2.0 * r**2) / (r**2 + a2) ** 2.5
        raise ValueError

    def b(self, r):
        return self.gb(r) / A0

    def db(self, r):
        return self.dgb(r) / A0

    def p(self, r):
        return law_p(self.b(r))

    def dp(self, r):
        return self.db(r) / law_Vpp(self.b(r))

    def inv_theta(self, r):
        """1/Theta in (km/s)^-2:  2|dp/dr| / (a0 p^2), p, dp in a0 units."""
        p = self.p(r)
        return 2.0 * np.abs(self.dp(r)) / (A0 * p**2)

    def theta(self, r):
        return 1.0 / self.inv_theta(r)

    def tabulate(self, r0=1e-5, r1=1e5, n=400001):
        """Tabulate ln r -> 1/Theta and g_b on a fine grid (fast interpolation)."""
        self._x = np.linspace(np.log(r0), np.log(r1), n)
        rr = np.exp(self._x)
        self._it = self.inv_theta(rr)
        self._gb = self.gb(rr)
        return self

    def inv_theta_fast(self, r):
        return np.interp(np.log(r), self._x, self._it)

    def g_law(self, r):
        return self.gb(r) + A0 * self.p(r)

    def V_law(self, r):
        return np.sqrt(r * self.g_law(r))

    @property
    def rb(self):
        return np.sqrt(self.GM / A0)

    @property
    def Vf(self):
        return (self.GM * A0) ** 0.25


def solve_hydro(bar, Ptilde_ref, r_ref=None, r0=1e-4, r1=2000.0, n=4000,
                rtol=1e-10, atol=1e-14):
    """Hydrostatic charge at sigma^2 = Theta(r) in g = g_b + G M_c/r^2.

    Variables y = [ln Pt, mu] with Pt = 4 pi G P  ((km/s)^4/kpc^2) and
    mu = G M_c ((km/s)^2 kpc).  rho_t = 4 pi G rho = Pt / Theta.
    d ln Pt/dr = -g/Theta,  d mu/dr = r^2 Pt/Theta.
    Integration variable x = ln r.  Ptilde_ref is Pt at r0 (centre).
    Returns dict of arrays on a log grid.
    """
    from scipy.integrate import solve_ivp
    if not hasattr(bar, "_x"):
        bar.tabulate()

    def rhs(x, y):
        r = np.exp(x)
        it = float(bar.inv_theta_fast(r))
        Pt = np.exp(y[0])
        g = bar.gb(r) + y[1] / r**2
        return [-g * it * r, r**3 * Pt * it]

    xs = np.linspace(np.log(r0), np.log(r1), n)
    sol = solve_ivp(rhs, (xs[0], xs[-1]), [np.log(Ptilde_ref), 0.0],
                    t_eval=xs, method="DOP853", rtol=rtol, atol=atol)
    r = np.exp(sol.t)
    lnPt, mu = sol.y
    gtot = bar.gb(r) + mu / r**2
    return dict(r=r, lnPt=lnPt, mu=mu, Mc=mu / G, Vc=np.sqrt(r * gtot),
                Vlaw=bar.V_law(r), rho=np.exp(lnPt) * bar.inv_theta(r) / (4 * np.pi * G),
                ok=sol.success)
