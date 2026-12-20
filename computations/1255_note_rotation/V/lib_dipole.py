"""V1255 - dipole tools: curvature R of the outer transport (note eqs 17.1-17.2), 2D quadrature check,
l=1 frozen-matter Hessian H_1 and gyroscopic growth rate (note section 18)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.linalg import eigh
from lib1255 import *


def S3(t):
    t = np.clip(t, 0, 1)
    return t * t * (3 - 2 * t)


def dS3(t):
    return np.where((t > 0) & (t < 1), 6 * t * (1 - t), 0.0)


def xi_note(x, x0=0.52, wdt=0.50, x1=4.0, w1=1.0):
    return S3((x - x0) / wdt) - S3((x - x1) / w1)


def dxi_note(x, x0=0.52, wdt=0.50, x1=4.0, w1=1.0):
    return dS3((x - x0) / wdt) / wdt - dS3((x - x1) / w1) / w1


class Profile:
    def __init__(self, model, u, M, Mtot):
        self.m, self.u, self.M, self.Mtot = model, u, M, Mtot
        x = model.x
        self.us = CubicSpline(x, u)
        P = model.energy(u, M, parts=True)
        self.P = P
        self.p, self.d = P['p'], P['d']
        lam, lu, luu, w = model.fields(u, M)
        self.lam, self.lu, self.luu, self.w = lam, lu, luu, w
        dM = np.diff(M)
        bV = np.zeros_like(x)
        bV[:-1] += 0.5 * model.U.A * dM; bV[1:] += 0.5 * model.U.A * dM
        self.b = bV / model.Vn
        self.ic = int(np.argmax(M >= Mtot * (1 - 1e-12)))
        self.xc = x[self.ic]

    def wfield(self, r):
        """carrier field w(r) (cumulative mass interpolated)"""
        Mi = np.interp(r, self.m.x, self.M)
        return Mi / np.maximum(r, 1e-12)**2

    def R_analytic(self, xi=xi_note, dxi=dxi_note, n=200001, xmax=6.0):
        B, kb = self.m.U.B, self.m.kb
        x = np.linspace(1e-4, xmax, n)
        u1 = self.us(x, 1)
        lam, lu, _ = lam_of_u(self.us(x))
        lp = lu * u1
        w = np.minimum(self.wfield(x), 0.99)
        X, Xp = xi(x), dxi(x)
        N = np.trapezoid(x**2 * u1**2 * X**2, x)
        grad = np.trapezoid(x**2 * u1**2 * Xp**2, x)
        field = np.trapezoid(x**2 * (2 * B * w * lp / x) * (vp(w) + 2 * (1 - lam) * w) * X**2, x)
        Dk = 0.5 * B * kb * np.trapezoid(x**2 * w**2 * (36 * lam**2 * lp / x**3 * X**2 +
                                                       lam * lp**2 * (12 * X**2 / x**2 + 8 * X * Xp / x + 2 * Xp**2)), x)
        return dict(N=N, grad=grad / N, field=field / N, Dk=Dk / N, R=(grad + field + Dk) / N)

    def energy_transport(self, eps, xi=xi_note, dxi=dxi_note, x0=0.5, x1=5.05, nx=40001, nth=96):
        """outer-shell energy (all terms that can change) of the transported state, 2D quadrature in source coords"""
        B, kb = self.m.U.B, self.m.kb
        x = np.linspace(x0, x1, nx)
        c, wc = np.polynomial.legendre.leggauss(nth)
        X, Xp = xi(x)[:, None], dxi(x)[:, None]
        cc = c[None, :]
        u1 = self.us(x, 1)[:, None]
        lam, lu, _ = lam_of_u(self.us(x))
        lam = lam[:, None]; lp = (lu * self.us(x, 1))[:, None]
        J = 1 + eps * Xp * cc
        xx = x[:, None]
        # y = x + eps xi z
        yz = xx * cc + eps * X
        yr = np.sqrt(xx**2 * (1 - cc**2) + yz**2)
        w = self.wfield(yr)
        Mi = np.interp(yr, self.m.x, self.M)
        wp = -2 * Mi / yr**3        # outside carriers
        F = lam * v(w) - (1 - lam)**2 * w**2 / 2
        grad = 0.5 * u1**2 / J
        # cohesion: |grad X|^2 = lam^2 (w'^2 + 2 w^2/y^2) + 2 lam w w' (yhat . grad lam) + w^2 |grad lam|^2
        # grad_y lam = lp e_r(x) / J ; yhat.e_r(x) = (x + eps xi c)/|y|
        yhat_er = (xx + eps * X * cc) / yr
        gl = lp / J
        coh = 0.5 * B * kb * lam * (lam**2 * (wp**2 + 2 * w**2 / yr**2) + 2 * lam * w * wp * yhat_er * gl + w**2 * gl**2)
        integ = (grad + (B * F + coh) * J) @ wc / 2.0
        return np.trapezoid(x**2 * integ, x)

    def R_fd(self, eps=1e-3, **kw):
        e0 = self.energy_transport(0.0, **kw)
        ep = self.energy_transport(eps, **kw)
        em = self.energy_transport(-eps, **kw)
        A = self.R_analytic()
        return 3 * (ep + em - 2 * e0) / (A['N'] * eps**2)

    # ---------- l = 1 operators on the model grid ----------
    def l1_ops(self, freg=1e-12):
        m = self.m
        x = m.x
        lam, lu, luu, w, b = self.lam, self.lu, self.luu, self.w, self.b
        p, d, B = self.p, self.d, m.U.B
        h, hl, hll = m.h(lam), m.hl(lam), m.hll(lam)
        g_l = 1 / (1 + lam)**2 - p * m.fl(lam) + b * (-1 + d * hl) + B * (v(w) + (1 - lam) * w**2)
        if getattr(m, 'gext', None) is not None:
            g_l = g_l + m.gext
        g_ll = -2 / (1 + lam)**3 - p * m.fll(lam) + b * d * hll - B * w**2
        V2 = g_l * luu + g_ll * lu**2
        n = m.N  # unknowns at nodes 1..N-1 (U(0)=0 for l=1, U(box)=0)
        idx = np.arange(1, n)
        Vn = m.Vn[idx]
        xi2 = 1 / x[idx]**2
        def stiff(coef_cells, coef_nodes):
            K = np.zeros((n - 1, n - 1))
            Wg = m.Wg * coef_cells
            # cell j between nodes j, j+1 -> unknown indices j-1, j
            for j in range(n):
                a_, b_ = j - 1, j
                wj = Wg[j]
                if 0 <= a_ < n - 1: K[a_, a_] += wj
                if 0 <= b_ < n - 1: K[b_, b_] += wj
                if 0 <= a_ < n - 1 and 0 <= b_ < n - 1:
                    K[a_, b_] -= wj; K[b_, a_] -= wj
            K[np.diag_indices(n - 1)] += Vn * coef_nodes
            return K
        fn = m.f(lam)
        fc = 0.5 * (fn[1:] + fn[:-1]) + freg
        KU = stiff(np.ones(n), 2 * xi2 + V2[idx])
        KP = stiff(fc, (fn[idx] + freg) * 2 * xi2)
        Mm = np.diag(Vn)
        Mf = np.diag(Vn * (fn[idx] + freg))
        D1 = -np.sqrt(2 * p) * m.fl(lam) * lu + np.sqrt(2 * m.zeta) * b * hl * lu
        Dm = np.diag(Vn * D1[idx])
        return KU, KP, Mm, Mf, Dm, V2

    def growth(self, freg=1e-12):
        KU, KP, Mm, Mf, Dm, V2 = self.l1_ops(freg)
        ev, evec = eigh(KU, Mm, subset_by_index=[0, 2])
        h1min = ev[0]
        def lmin(s):
            Q = KU + s * s * Mm + s * s * Dm @ np.linalg.solve(KP + s * s * Mf, Dm)
            return eigh(Q, Mm, eigvals_only=True, subset_by_index=[0, 0])[0]
        s0 = np.sqrt(-h1min) if h1min < 0 else None
        if s0 is None:
            return h1min, ev, np.nan
        hi = s0 * 1.0001
        s = brentq(lmin, 1e-6 * s0, hi, xtol=1e-10)
        return h1min, ev, s, evec[:, 0]
