"""Independent verifier (V) solver for study 1092.

Stiffening cohesion: kappa(q) = kappa0 * U1''(q)^n, U1'' = 1/s + 1/s^3 - 1, s = sqrt(1 - q/a0).
Radial energy J[q] = int r^2 { V(q) - g_b q + kappa(q)/2 [q'^2 + 2 q^2/r^2] } dr.
Discretisation: nodal (trapezoid) quadrature for the local terms, element midpoint for the
gradient term; minimised by a damped Newton method (tridiagonal Hessian) with an energy
line search and the box q in [0, a0).  Everything is normalised: x = q/a0, gn = g/a0.
"""
import numpy as np
from scipy.linalg import solve_banded

A0 = 3493.01          # (km/s)^2/kpc
G = 4.30091e-6
SPARC = "/home/claude/untrusted/sparc"


# ------------------------------------------------------------------ potential (normalised)
def s_of(x):
    return np.sqrt(np.maximum(1.0 - x, 1e-300))


def Vn(x):
    s = s_of(x)
    return (1 - s) ** 3 * (5.0 / 3.0 + s)


def dVn(x):
    s = s_of(x)
    return 2 * x * (1 / s - 1)


def d2Vn(x):
    s = s_of(x)
    return 1 / s + 1 / s ** 3 - 2


def W_derivs(x):
    """U1'' and its first two derivatives w.r.t. x (normalised)."""
    s = s_of(x)
    W = 1 / s + 1 / s ** 3 - 1
    W1 = 0.5 * (1 / s ** 3 + 3 / s ** 5)
    W2 = 0.25 * (3 / s ** 5 + 15 / s ** 7)
    return W, W1, W2


def kappa_derivs(x, k0, n):
    if k0 == 0:
        z = np.zeros_like(x)
        return z, z, z
    if n == 0:
        return k0 * np.ones_like(x), np.zeros_like(x), np.zeros_like(x)
    W, W1, W2 = W_derivs(x)
    k = k0 * W ** n
    k1 = k0 * n * W ** (n - 1) * W1
    if n == 1:
        k2 = k0 * W2
    else:
        k2 = k0 * (n * (n - 1) * W ** (n - 2) * W1 ** 2 + n * W ** (n - 1) * W2)
    return k, k1, k2


def law_x(gn):
    """Solve dVn(x) = gn for x in [0,1); gn<=0 -> 0.  Work in s: 2(1-s)^2(1+s)/s = gn."""
    gn = np.asarray(gn, float)
    out = np.zeros_like(gn)
    m = gn > 0
    g = gn[m]
    lo = np.zeros_like(g)
    hi = np.ones_like(g)
    for _ in range(70):  # bisection on s (f decreasing in s)
        mid = 0.5 * (lo + hi)
        f = 2 * (1 - mid) ** 2 * (1 + mid) / np.maximum(mid, 1e-300) - g
        big = f > 0
        lo = np.where(big, mid, lo)
        hi = np.where(big, hi, mid)
    s = 0.5 * (lo + hi)
    out[m] = 1 - s * s
    return out


# ------------------------------------------------------------------ discrete energy
class Problem:
    def __init__(self, r, gn, k0, n):
        """r: nodes (r[0]=0), gn: normalised g_b at nodes.  BC: x[0]=0, x[-1]=law."""
        self.r = r
        self.gn = np.maximum(gn, 0.0)   # g_b<0 clipped (q>=0 domain), see report
        self.k0 = k0
        self.n = n
        h = np.diff(r)
        self.h = h
        w = np.zeros_like(r)
        w[:-1] += h / 2
        w[1:] += h / 2
        self.w = w
        self.rm2 = (0.5 * (r[:-1] + r[1:])) ** 2
        self.r2 = r ** 2
        self.xR = law_x(self.gn[-1:])[0]

    def energy(self, x):
        k, _, _ = kappa_derivs(x, self.k0, self.n)
        nod = self.w * (self.r2 * (Vn(x) - self.gn * x) + k * x * x)
        m = 0.5 * (x[:-1] + x[1:])
        d = np.diff(x) / self.h
        km, _, _ = kappa_derivs(m, self.k0, self.n)
        el = self.h * self.rm2 * km * d * d / 2
        return nod.sum() + el.sum()

    def grad_hess(self, x, exact=True):
        k, k1, k2 = kappa_derivs(x, self.k0, self.n)
        r2, w = self.r2, self.w
        g = w * (r2 * (dVn(x) - self.gn) + k1 * x * x + 2 * k * x)
        Hd = w * (r2 * d2Vn(x) + k2 * x * x + 4 * k1 * x + 2 * k)
        h = self.h
        m = 0.5 * (x[:-1] + x[1:])
        d = np.diff(x) / h
        km, km1, km2 = kappa_derivs(m, self.k0, self.n)
        R = self.rm2
        pm = R * km1 * d * d / 2
        pd = R * km * d
        pmm = R * km2 * d * d / 2
        pmd = R * km1 * d
        pdd = R * km
        # element gradient
        g[:-1] += h * pm / 2 - pd
        g[1:] += h * pm / 2 + pd
        # element hessian: h*(a a^T pmm + (a b^T + b a^T) pmd + b b^T pdd), a=(.5,.5), b=(-1,1)/h
        if exact:
            Haa = h * pmm / 4 - pmd + pdd / h
            Hbb = h * pmm / 4 + pmd + pdd / h
            Hab = h * pmm / 4 - pdd / h
        else:
            Haa = pdd / h
            Hbb = pdd / h
            Hab = -pdd / h
        Hd = Hd.copy()
        Hd[:-1] += Haa
        Hd[1:] += Hbb
        return g, Hd, Hab

    def _newton_dir(self, x, gi, free, exact, lam):
        _, Hd, Ho = self.grad_hess(x, exact=exact)
        d_ = Hd[1:-1].copy()
        if lam > 0:
            d_ = d_ + lam * np.abs(d_).max()
        o_ = Ho[1:-1].copy()
        d_[~free] = 1.0
        o_[~free[:-1]] = 0
        o_[~free[1:]] = 0
        ab = np.zeros((3, d_.size))
        ab[0, 1:] = o_
        ab[1] = d_
        ab[2, :-1] = o_
        try:
            p = solve_banded((1, 1), ab, -gi * free)
        except Exception:
            return None
        if np.all(np.isfinite(p)) and np.dot(p, gi) < 0:
            return p
        return None

    def solve(self, x0=None, tol=1e-10, maxit=300):
        if x0 is None:
            x = law_x(self.gn)
        else:
            x = np.array(x0, float)
        x[0] = 0.0
        x[-1] = self.xR
        x = np.clip(x, 0.0, 1 - 1e-12)
        E = self.energy(x)
        scale = np.sum(self.w * self.r2) + 1e-300
        gnorm = np.inf
        for it in range(maxit):
            g, _, _ = self.grad_hess(x, exact=False)
            gi = g[1:-1]
            free = ~((x[1:-1] <= 0) & (gi > 0))
            gnorm = np.sqrt(np.sum((gi * free) ** 2) / gi.size) / scale * self.r[-1]
            if gnorm < tol:
                return x, E, it, gnorm
            p = None
            for exact, lam in ((True, 0.0), (False, 0.0), (False, 1e-6), (False, 1e-3), (False, 1e-1)):
                p = self._newton_dir(x, gi, free, exact, lam)
                if p is not None:
                    break
            if p is None:
                p = -gi * free
            t = 1.0
            ok = False
            for _ in range(60):
                xn = x.copy()
                xn[1:-1] = np.clip(x[1:-1] + t * p, 0.0, 1 - 1e-12)
                En = self.energy(xn)
                if np.isfinite(En) and En <= E:
                    ok = True
                    break
                t *= 0.5
            if not ok:
                return x, E, it, gnorm
            if E - En < 1e-16 * abs(E) and t < 1e-6:
                x, E = xn, En
                return x, E, it, gnorm
            x, E = xn, En
        return x, E, maxit, gnorm


# ------------------------------------------------------------------ data
def read_table():
    rows = {}
    with open(f"{SPARC}/SPARC_Lelli2016c.mrt") as f:
        lines = f.read().splitlines()
    for ln in lines:
        p = ln.split()
        if len(p) < 18:
            continue
        try:
            vals = [float(v) for v in p[1:18]]
        except ValueError:
            continue
        name = p[0]
        rows[name] = dict(D=vals[1], eD=vals[2], inc=vals[4], einc=vals[5], L=vals[6],
                          SBdisk=vals[11], MHI=vals[12], Q=int(vals[16]))
    return rows


def read_rotmod(name):
    d = np.loadtxt(f"{SPARC}/rotmod/{name}_rotmod.dat", comments="#")
    return d[:, :6]


def make_grid(rdata, Rout_unit, N=400, rc=None):
    """Geometric-like grid r = rc (exp(uL)-1) on [0,Rout], merged with data radii."""
    if rc is None:
        rc = max(0.02, 0.1 * rdata[0])
    L = np.log(Rout_unit / rc + 1)
    u = np.linspace(0, 1, N + 1)
    r = rc * (np.exp(u * L) - 1)
    r[-1] = Rout_unit
    r = np.union1d(r, rdata)
    # drop nodes too close to data radii (keep data radii)
    keep = np.ones(r.size, bool)
    isdata = np.isin(r, rdata)
    for i in range(1, r.size):
        if not isdata[i] and i < r.size - 1:
            dl = r[i] - r[i - 1]; dr = r[i + 1] - r[i]
            if min(dl, dr) < 0.05 * max(dl, dr):
                keep[i] = False
    r = r[keep]
    idx = np.searchsorted(r, rdata)
    return r, idx


def gb_components(rtab, comp_g, rgrid):
    """comp_g: acceleration at data radii (table units).  linear interp, g~r inside, ~r^-2 outside."""
    out = np.interp(rgrid, rtab, comp_g)
    inn = rgrid < rtab[0]
    out[inn] = comp_g[0] * rgrid[inn] / rtab[0]
    o = rgrid > rtab[-1]
    out[o] = comp_g[-1] * (rtab[-1] / rgrid[o]) ** 2
    return out
