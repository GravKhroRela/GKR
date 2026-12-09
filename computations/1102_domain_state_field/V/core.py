"""Dossier 1102 - verifier V. Core: radial state-field energy F[u] and critical K_u.

Units: kpc, km/s, Msun.  Energy density in Msun (km/s)^2 / kpc^3.
F[u] = int 4 pi r^2 [ K/2 u'^2 + A(r) lam(u) - B(r) lam(u)^2 ] dr ,  u(R)=0
A = U1(q)/(4piG) + B - rho sig*^2 + D ,  B = q^2/(8 pi G) ,  D = 25.1 rhobar_c sig*^2
Optional relaxed penalty Pi(lam) = D lam/(1+lam) instead of D lam.
"""
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize, brentq

G = 4.30091e-6                       # kpc (km/s)^2 / Msun
A0 = 1.132e-10 * 3.08568e19 / 1e6  # a0 in (km/s)^2/kpc (= 3493)
SIGS = 248.0                         # km/s
RHOBAR = 0.12 * 277.5                # Msun/kpc^3  (Omega_c h^2 = 0.12)
DPEN = 25.1 * RHOBAR * SIGS**2
FOURPIG = 4 * np.pi * G


def U1(p):
    """calU_1(p) = 4 pi G U_1(p), p <= a0 (capped)."""
    p = np.minimum(np.abs(p), 0.999999 * A0)
    s = np.sqrt(1 - p / A0)
    return p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)


def law_q(gN):
    """phantom field psi_ph for Newtonian baryonic field gN (law of the article)."""
    B = 6 * A0
    gN = np.atleast_1d(gN)
    out = np.zeros_like(gN, dtype=float)
    for i, x in enumerate(gN):
        if x <= 0:
            continue
        Dt = lambda y: y * (np.sqrt(1 + 9 * y * y) - 3 * y)
        f = lambda y: 2 * B * (y - Dt(y)) - x
        hi = 1.0
        while f(hi) < 0:
            hi *= 2
        y = brentq(f, 0, hi, xtol=1e-14)
        out[i] = B * (2 * y - Dt(y)) - x
    return out


class Obj:
    """Radial object: grid r (r[0]=0, r[-1]=R), charge density rho and field q at nodes."""

    def __init__(self, r, rho, q, name="", relaxed=False):
        self.name = name
        self.r = r
        self.h = np.diff(r)
        self.W = 4 * np.pi * (r[1:]**3 - r[:-1]**3) / 3       # shell volumes
        c = np.zeros_like(r)
        c[:-1] += self.W / 2
        c[1:] += self.W / 2
        self.c = c                                            # lumped nodal volumes
        self.rho = rho
        self.q = q
        self.B = q**2 / (2 * FOURPIG)
        self.relaxed = relaxed
        self.Aloc = U1(q) / FOURPIG + self.B - rho * SIGS**2  # without penalty
        self.A = self.Aloc + DPEN

    # energy of u on free nodes (last node fixed to 0)
    def energy(self, uf, K):
        u = np.append(uf, 0.0)
        lam = np.sin(np.pi * u / 2)**2
        dl = 0.5 * np.pi * np.sin(np.pi * u)
        du = np.diff(u) / self.h
        Eg = 0.5 * K * np.sum(self.W * du**2)
        if self.relaxed:
            pen = DPEN * lam / (1 + lam)
            dpen = DPEN / (1 + lam)**2
        else:
            pen = DPEN * lam
            dpen = DPEN * np.ones_like(lam)
        dens = self.Aloc * lam - self.B * lam**2 + pen
        Ep = np.sum(self.c * dens)
        # gradient
        g = np.zeros_like(u)
        flux = K * self.W * du / self.h
        g[:-1] -= flux
        g[1:] += flux
        g += self.c * (self.Aloc - 2 * self.B * lam + dpen) * dl
        return Eg + Ep, g[:-1]

    def stiffness(self):
        n = len(self.r)
        S = np.zeros((n, n))
        w = self.W / self.h**2
        idx = np.arange(n - 1)
        S[idx, idx] += w
        S[idx + 1, idx + 1] += w
        S[idx, idx + 1] -= w
        S[idx + 1, idx] -= w
        return S[:-1, :-1]

    def K_spont(self):
        """largest K for which u=0 is linearly unstable (0 if never)."""
        S = self.stiffness()
        P = np.diag(-self.c[:-1] * self.A[:-1] * np.pi**2 / 2)
        n = S.shape[0]
        nu = eigh(P, S, eigvals_only=True, subset_by_index=[n - 1, n - 1])[0]
        return max(nu, 0.0)

    def minimise(self, K, u0=None):
        """L-BFGS-B in scaled variables x_i = u_i * s_i, s_i^2 ~ Hessian diagonal (Jacobi preconditioning)."""
        n = len(self.r) - 1
        if u0 is None:
            u0 = np.ones(n)
        sc = self.Fscale()
        w = self.W / self.h**2
        d = np.zeros(len(self.r)); d[:-1] += K * w; d[1:] += K * w
        d += self.c * np.abs(self.A) * np.pi**2 / 2
        s = np.sqrt(d[:-1] / np.mean(d[:-1]))
        def fun(x):
            f, g = self.energy(x / s, K)
            return f / sc, g / s / sc
        res = minimize(fun, u0 * s, jac=True, method="L-BFGS-B",
                       bounds=list(zip(np.zeros(n), s)), options=dict(maxiter=20000, maxcor=30, ftol=1e-14, gtol=1e-12))
        return res.fun * sc, res.x / s

    def Fscale(self):
        if not hasattr(self, "_sc"):
            self._sc = np.sum(self.c * np.abs(self.Aloc - self.B + DPEN))
        return self._sc

    def eigmode(self):
        S = self.stiffness()
        P = np.diag(-self.c[:-1] * self.A[:-1] * np.pi**2 / 2)
        n = S.shape[0]
        nu, v = eigh(P, S, subset_by_index=[n - 1, n - 1])
        v = np.abs(v[:, 0]); return v / v.max()

    def K_plateau(self, Ks, tol=2e-3):
        """largest K for which the polarised (plateau) branch, continued from u=1, has F<0."""
        sc = self.Fscale()
        K = 0.3 * Ks if Ks > 0 else 1e10
        ok = lambda f, u: f < -1e-7 * sc and np.max(u) > 0.9
        f, u = self.minimise(K)
        while not ok(f, u):
            K /= 3
            if K < 1e3:
                return 0.0
            f, u = self.minimise(K)
        lo, ulo, hi = K, u, None
        while hi is None:
            K2 = lo * 1.2
            f, u = self.minimise(K2, ulo)
            if ok(f, u): lo, ulo = K2, u
            else: hi = K2
        while hi / lo > 1 + tol:
            mid = np.sqrt(lo * hi)
            f, u = self.minimise(mid, ulo)
            if ok(f, u): lo, ulo = mid, u
            else: hi = mid
        self.u_pl = ulo
        return lo

    def Fmin_multi(self, K):
        """min of F over several starts: u=1, scaled linear mode (0.2,0.5,0.8)."""
        n = len(self.r) - 1
        m = self.eigmode()
        best = 0.0
        for s in [np.ones(n), 0.2 * m, 0.5 * m, 0.8 * m, np.minimum(1, 3 * m)]:
            f, u = self.minimise(K, s)
            best = min(best, f)
        return best / self.Fscale()

    def Fmin(self, K):
        f, _ = self.minimise(K)
        return f


def grid(R, rmin, n=900):
    r = np.concatenate([[0.0], np.geomspace(rmin, R, n)])
    return r


def cored_iso(V, rc, R, n=600, name="", relaxed=False):
    """cored isothermal charge rho = V^2 / (4 pi G (r^2 + rc^2))."""
    r = grid(R, rc * 1e-3, n)
    rho = V**2 / (FOURPIG * (r**2 + rc**2))
    M = V**2 * (r - rc * np.arctan(r / rc)) / G
    q = np.zeros_like(r)
    q[1:] = G * M[1:] / r[1:]**2
    return Obj(r, rho, q, name, relaxed)


def jacobi(V, rc, D, Vh=200.0, fac=2.0):
    """tidal radius in isothermal host: G M(rt)/rt^3 = fac Vh^2 / D^2."""
    M = lambda r: V**2 * (r - rc * np.arctan(r / rc)) / G
    f = lambda r: G * M(r) / r**3 - fac * Vh**2 / D**2
    return brentq(f, 1e-4 * rc, 1e4 * D)


def wall_radius(V, rc, thr=12.55):
    rho_w = thr * RHOBAR
    return np.sqrt(V**2 / (FOURPIG * rho_w) - rc**2)
