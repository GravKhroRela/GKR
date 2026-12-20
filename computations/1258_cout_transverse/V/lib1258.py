"""V1258 - l=1 block (frozen matter, profile D) with an internal axis n (director) tilted by beta(x):
H-form (normalisation of dossier 1255: 6 x angular mean of the energy density, x^2 dx):
  Q[U,beta] = H1[U] + 2 kp int x^2 g_p (U/x - u' beta)^2 + 2 gam int x^2 w^m g_l beta^2 + 2 kn int x^2 g_n beta'^2
  (transverse gradient wrt the axis; locking (gam/2) w^m g_l |n x w^|^2 ; Frank (kn/2) g_n |grad n|^2, <|grad n|^2>_2 = (2/3) beta'^2)
beta is static (slaved): Schur complement, min eigenvalue wrt the U mass matrix."""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from scipy.linalg import eigh, solve
from lib1255 import *
import lib_dipole as LD

d = np.load('/home/claude/gkr/dossier_1255/V/prof_D.npz')
m = Model('D', x=d['x']); U = m.U
Pr = LD.Profile(m, d['u'], d['M'], float(d['Mtot']))
KU, KP, Mm, Mf, Dm, V2 = Pr.l1_ops()
X = m.x; idx = np.arange(1, m.N)
x = X[idx]; Vn = m.Vn[idx]
up = Pr.us(X, 1)                    # u' at nodes
lam = Pr.lam; w = Pr.w; u = d['u']
WEIGHTS = {'1': np.ones_like(X), 'u2': u**2, 'lam': lam, 'fD': m.f(lam)}


def frank_stiff(gn_nodes):
    n = m.N
    gc = 0.5 * (gn_nodes[1:] + gn_nodes[:-1])
    Wg = m.Wg * gc
    K = np.zeros((n - 1, n - 1))
    for j in range(n):
        a_, b_ = j - 1, j
        if 0 <= a_ < n - 1: K[a_, a_] += Wg[j]
        if 0 <= b_ < n - 1: K[b_, b_] += Wg[j]
        if 0 <= a_ < n - 1 and 0 <= b_ < n - 1:
            K[a_, b_] -= Wg[j]; K[b_, a_] -= Wg[j]
    return K

_FR = {}


def block(kp, gam, kn, wp='1', wl='u2', wn='u2', mexp=2, reg=1e-14):
    gp = WEIGHTS[wp][idx]; gl = WEIGHTS[wl][idx]
    A = KU + np.diag(Vn * 2 * kp * gp / x**2)
    if gam is None:                    # rigid axis (dossier 1255)
        return A
    B = np.diag(-Vn * 2 * kp * gp * up[idx] / x)
    C = np.diag(Vn * (2 * kp * gp * up[idx]**2 + 2 * gam * np.abs(w[idx])**mexp * gl) + reg)
    if kn > 0:
        if wn not in _FR:
            _FR[wn] = frank_stiff(WEIGHTS[wn])
        C = C + 2 * kn * _FR[wn]
    return A - B @ solve(C, B, assume_a='sym')


def mineig(S):
    return eigh(S, Mm, eigvals_only=True, subset_by_index=[0, 0])[0]


def crit(fun, lo, hi, n=60):
    """bisection in log space for the zero of an increasing function"""
    flo, fhi = fun(lo), fun(hi)
    if flo > 0: return lo, flo, fhi
    if fhi < 0: return np.inf, flo, fhi
    for _ in range(n):
        mid = np.sqrt(lo * hi)
        if fun(mid) < 0: lo = mid
        else: hi = mid
        if hi / lo < 1 + 1e-4: break
    return np.sqrt(lo * hi), flo, fhi
