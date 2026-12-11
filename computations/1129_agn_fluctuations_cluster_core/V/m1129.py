"""Dossier 1129, verifier V: cluster model (charge NFW + static BCG + central gas).

Units: kpc, Msun, km/s.  Time unit kpc/(km/s) = 0.97779 Gyr.
"""
import numpy as np
from scipy.optimize import brentq, least_squares

G = 4.30091e-6
TU_GYR = 0.977792          # Gyr per kpc/(km/s)
H0, h = 70.0, 0.7
OM, OL, Z = 0.30, 0.70, 0.25
FCH = 0.844                # charge fraction of NFW (protocol)
MSUN_G = 1.989e33
KMS2_CGS = 1e10            # (km/s)^2 -> (cm/s)^2


def rho_crit(z=Z):
    Hz = H0 * np.sqrt(OM * (1 + z) ** 3 + OL) / 1e3
    return 3 * Hz ** 2 / (8 * np.pi * G)


def c200_dm14(M200, z=Z):
    b = -0.101 + 0.026 * z
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * z ** 1.21)
    return 10 ** (a + b * np.log10(M200 * h / 1e12))


class Halo:
    """Charge = FCH * NFW."""
    def __init__(self, M200, z=Z):
        self.M200 = M200
        self.c = c200_dm14(M200, z)
        self.r200 = (3 * M200 / (800 * np.pi * rho_crit(z))) ** (1 / 3)
        self.rs = self.r200 / self.c
        self.mc = np.log(1 + self.c) - self.c / (1 + self.c)
        self.Mn = FCH * M200 / self.mc          # 4 pi rho_s rs^3 (charge)

    def M(self, r):
        x = np.asarray(r, float) / self.rs
        return self.Mn * (np.log1p(x) - x / (1 + x))

    def rho(self, r):
        x = np.asarray(r, float) / self.rs
        return self.Mn / (4 * np.pi * self.rs ** 3) / (x * (1 + x) ** 2)

    def phi(self, r):
        r = np.asarray(r, float)
        return -G * self.Mn * np.log1p(r / self.rs) / r


class Hern:
    def __init__(self, M, a):
        self.Mt, self.a = M, a

    def M(self, r):
        r = np.asarray(r, float)
        return self.Mt * r ** 2 / (r + self.a) ** 2

    def rho(self, r):
        r = np.asarray(r, float)
        return self.Mt * self.a / (2 * np.pi * r * (r + self.a) ** 3)

    def phi(self, r):
        return -G * self.Mt / (np.asarray(r, float) + self.a)


def bcg(Ms=1e12, Re=30.0):
    return Hern(Ms, Re / 1.8153)


# ---------------------------------------------------------------- fits
def fit_gnfw_beta(r, rho, rs, w=None):
    """rho = A (r/rs)^-b (1+r/rs)^(b-3); rs fixed; free A, b. log residuals."""
    y = np.log(rho)
    x = r / rs
    w = np.ones_like(r) if w is None else w
    def res(p):
        return w * (p[0] - p[1] * np.log(x) + (p[1] - 3) * np.log1p(x) - y)
    s = least_squares(res, [y.mean(), 1.0], bounds=([-np.inf, -1.0], [np.inf, 3.0]))
    return s.x[1]


def fit_cnfw_rcore(r, rho, rs, w=None):
    """rho = A / ((rc/rs + r/rs)(1+r/rs)^2); rs fixed; free A, rc."""
    y = np.log(rho)
    x = r / rs
    w = np.ones_like(r) if w is None else w
    def res(p):
        rc = np.exp(p[1])
        return w * (p[0] - np.log(rc / rs + x) - 2 * np.log1p(x) - y)
    best = None
    for l0 in np.log([0.1, 3.0, 30.0]):
        s = least_squares(res, [y.mean(), l0], bounds=([-np.inf, np.log(1e-4)], [np.inf, np.log(1e3)]))
        if best is None or s.cost < best.cost:
            best = s
    return np.exp(best.x[1])


def slope_fit(r, rho, w=None):
    w = np.ones_like(r) if w is None else w
    p = np.polyfit(np.log(r), np.log(rho), 1, w=w)
    return -p[0]


# ---------------------------------------------------------------- Eddington DF
class Model:
    """Charge (tracer of Eddington DF) in total potential charge+BCG+gas(Mg)."""
    def __init__(self, M200, Ms=1e12, Re=30.0, Mg=0.0, ag=5.0):
        self.h = Halo(M200)
        self.b = bcg(Ms, Re)
        self.g = Hern(Mg, ag)
        self.Mg = Mg
        self.rg = np.logspace(-5, np.log10(1e3 * self.h.r200), 6000)
        self.lrg = np.log(self.rg)
        self.psi = -self.phi(self.rg)                 # decreasing in r
        self._eddington()

    def phi(self, r):
        return self.h.phi(r) + self.b.phi(r) + self.g.phi(r)

    def Mtot(self, r):
        return self.h.M(r) + self.b.M(r) + self.g.M(r)

    def _eddington(self):
        r, psi = self.rg, self.psi
        rho = self.h.rho(r)
        # d rho / d psi via chain rule on log grid
        drho_dr = np.gradient(rho, r)
        dpsi_dr = -G * self.Mtot(r) / r ** 2
        self.drdp = drho_dr / dpsi_dr                 # function of psi (psi descending)
        lp = psi[::-1]; dd = self.drdp[::-1]
        self._lp, self._dd = lp, dd
        rk = np.logspace(-4.5, np.log10(300 * self.h.r200), 1500)
        eps = -self.phi(rk)[::-1]                     # ascending
        t = np.logspace(-8, 0, 800)
        F = np.empty_like(eps)
        for k, e in enumerate(eps):
            s = np.sqrt(e) * t
            g = np.interp(e - s ** 2, lp, dd) * 2
            F[k] = np.trapezoid(g * s, np.log(s)) + g[0] * s[0]
        dF = np.gradient(F, eps)
        self.eps = eps
        self.lrE = np.log(rk[::-1])                   # radius where psi = eps
        self.f = dF / (np.sqrt(8) * np.pi ** 2)
        self.fmin = self.f.min()
        self.f = np.clip(self.f, 0, None)

    def fE(self, e):
        e = np.asarray(e, float)
        lr = np.interp(e, self.eps, self.lrE)
        return np.interp(-lr, -self.lrE, self.f) * (e > self.eps[0])

    def rho_kept(self, r, eps_cut):
        """Density of particles with binding energy > eps_cut."""
        r = np.atleast_1d(r)
        out = np.zeros_like(r)
        psi = -self.phi(r)
        q = (np.arange(300) + 0.5) / 300
        for i, (ps) in enumerate(psi):
            if ps <= eps_cut:
                continue
            vmax = np.sqrt(2 * (ps - eps_cut))
            v = vmax * q
            out[i] = 4 * np.pi * np.sum(self.fE(ps - 0.5 * v ** 2) * v ** 2) * vmax / 300
        return out


# ---------------------------------------------------------------- orbits (vectorised)
def turning_points(phi, E, L, r0):
    """peri, apo for p(r)=2(E-phi)-L^2/r^2, given r0 inside the orbit."""
    def p(r):
        return 2 * (E - phi(r)) - L ** 2 / r ** 2
    lo = np.full_like(r0, np.log(1e-7)); hi = np.log(r0)
    for _ in range(70):
        m = 0.5 * (lo + hi); pm = p(np.exp(m)) > 0
        hi = np.where(pm, m, hi); lo = np.where(pm, lo, m)
    rp = np.exp(hi)
    lo = np.log(r0); hi = np.full_like(r0, np.log(1e6))
    for _ in range(70):
        m = 0.5 * (lo + hi); pm = p(np.exp(m)) > 0
        lo = np.where(pm, m, lo); hi = np.where(pm, hi, m)
    ra = np.exp(lo)
    return rp, ra


NQ = 96
_TH = (np.arange(NQ) + 0.5) / NQ * np.pi


def orbit_avg(phi, E, L, rp, ra, X=None):
    """Return (J_r, T_r/2, <X>) ; X callable of r."""
    c = 0.5 * (ra + rp)[:, None]; d = 0.5 * (ra - rp)[:, None]
    r = c - d * np.cos(_TH)[None, :]
    drdth = d * np.sin(_TH)[None, :]
    vr2 = 2 * (E[:, None] - phi(r)) - (L[:, None] / r) ** 2
    vr = np.sqrt(np.clip(vr2, 1e-30, None))
    dth = np.pi / NQ
    Jr = np.sum(vr * drdth, 1) * dth / np.pi
    T = np.sum(drdth / vr, 1) * dth
    Xa = None
    if X is not None:
        Xa = np.sum(X(r) * drdth / vr, 1) * dth / T
    return Jr, T, Xa


def sample_kept(model, rcut, N, rng, wexp=0.0, r0w=5.0):
    """Sample N charge particles bound within rcut (binding energy > psi(rcut)).
    Optional mass refinement: proposal density ~ rho_kept r^2 / w(r), w = ((r+r0w)/rcut)^wexp,
    particle masses ~ w.  Returns r, vr, vt, m, eps_cut, (rgrid, Mkept(r))."""
    eps_cut = -model.phi(rcut)
    rg = np.logspace(-4, np.log10(rcut), 1500)
    rk = model.rho_kept(rg, eps_cut)
    dM = 4 * np.pi * rg ** 2 * rk
    Mk = np.concatenate([[0], np.cumsum(0.5 * (dM[1:] + dM[:-1]) * np.diff(rg))])
    w = ((rg + r0w) / rcut) ** wexp
    q = dM / w
    Q = np.concatenate([[0], np.cumsum(0.5 * (q[1:] + q[:-1]) * np.diff(rg))])
    r = np.interp(rng.random(N), Q / Q[-1], rg)
    psi = -model.phi(r)
    vmax = np.sqrt(2 * np.clip(psi - eps_cut, 0, None))
    vg = np.linspace(0, 1, 300)[None, :] * vmax[:, None]
    f = model.fE(psi[:, None] - 0.5 * vg ** 2) * vg ** 2
    c = np.cumsum(f, 1); c /= c[:, -1:]
    u = rng.random(N)
    v = np.empty(N)
    for i in range(N):
        v[i] = np.interp(u[i], c[i], vg[i])
    mu = rng.uniform(-1, 1, N)
    vr = v * mu
    vt = v * np.sqrt(1 - mu ** 2)
    m = ((r + r0w) / rcut) ** wexp
    m *= Mk[-1] / m.sum()
    return r, vr, vt, m, eps_cut, (rg, Mk)
