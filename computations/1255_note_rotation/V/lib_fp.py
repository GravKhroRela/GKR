"""V1255 - robust initial guess: fixed point between (i) the carrier law with drift at kappa=0,
y_b = lam v'(w) - (1-lam)^2 w + (A/B)(1 - d h_lam) lam_x  (mu = const in the support), mass capped at Mtot,
and (ii) Newton on u at fixed carriers (full E_rot)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
import scipy.sparse.linalg as spla
from lib1255 import *


def w_drift(lam, rhs):
    """solve lam v'(w) - (1-lam)^2 w = rhs (vectorised Newton, branch with F_ww>0)"""
    w = w_law(np.maximum(rhs, 1e-14) / np.maximum(lam, 1e-6))
    for _ in range(60):
        f = lam * vp(w) - (1 - lam)**2 * w - rhs
        fp = lam * vpp(w) - (1 - lam)**2
        w = np.clip(w - f / np.where(fp > 1e-12, fp, 1e-12), 1e-14, 0.99)
    return w


def carriers_from_u(model, u, Mtot, d):
    U = model.U
    x = model.x
    lam, lu, _ = lam_of_u(u)
    lx = lu * np.gradient(u, x)
    rhs = U.yb(x) - (U.A / U.B) * (1 - d * model.hl(lam)) * lx
    w = w_drift(lam, rhs)
    M = x**2 * w
    M = np.maximum.accumulate(M)
    ic = int(np.argmax(M >= Mtot)) if np.any(M >= Mtot) else len(M) - 1
    M[ic:] = Mtot
    return M


def u_newton(model, u, M, Mtot, maxit=40, tol=1e-12):
    S = Solver(model, Mtot)
    N = model.N
    for it in range(maxit):
        gu, gM = model.grad(u, M)
        g = gu[:-1]
        if np.max(np.abs(g)) < tol:
            break
        P = model.energy(u, M, parts=True)
        H = S.hess_loc(u, M, 1, (P['d'], P['p']))
        ghu, ghM, gfu, gfM = model.grads_I(u, M)
        vv = ghu[:-1] - P['bf'] * gfu[:-1]
        c = 2 * model.zeta / P['If']
        lu = spla.splu(H)
        y1 = lu.solve(-g); y2 = lu.solve(vv)
        du = y1 - y2 * (c * (vv @ y1)) / (1 + c * (vv @ y2))
        t = 1.0
        g0 = np.max(np.abs(g))
        for _ in range(30):
            u1 = u.copy(); u1[:-1] = np.clip(u[:-1] + t * du, 0, 1)
            if np.max(np.abs(model.grad(u1, M)[0][:-1])) < g0 * (1 - 0.1 * t):
                break
            t *= 0.5
        u = u1
    return u


def fixed_point(model, u, Mtot, nit=60, relax=0.5, verbose=False):
    P = None
    d = 0.8
    M = carriers_from_u(model, u, Mtot, d)
    for it in range(nit):
        u = u_newton(model, u, M, Mtot)
        P = model.energy(u, M, parts=True)
        d = P['d']
        Mn = carriers_from_u(model, u, Mtot, d)
        dmax = np.max(np.abs(Mn - M)) / Mtot
        M = relax * Mn + (1 - relax) * M
        if verbose:
            print(f'   fp {it}: p={P["p"]:.5f} d={d:.5f} dM={dmax:.2e}', flush=True)
        if dmax < 1e-7:
            break
    return u, M
