"""V1263 - l=1 block on profile D (frozen matter) for the transverse stiffness read on the direction of the
slice acceleration a = grad(Phi)/c^2 (Phi = lapse potential = baryons + charge).
Normalisation (dossiers 1255/1258): Q = 6 int x^2 <second-order energy density / Pi0> dx = 3 e''.
Term: (K_u k/2) F(|a|/a_s) |grad u - (ahat.grad u) ahat|^2 ; delta Phi = a0 L psi(x) cos(theta):
  Q_perp = 2k int x^2 F (U/x - u' psi/(x wt))^2 dx     (wt = |grad Phi|/a0 background, outward)
  Q_Phi  = s*B int x^2 (psi'^2 + 2 psi^2/x^2) dx + s*B*2*Xbox*psi_N^2  (Newtonian stiffness |grad dPhi|^2/8piG, s=1;
           exterior harmonic tail psi ~ 1/x^2 beyond the box)
psi is slaved (lapse = constraint): Schur complement. s = inf  <=>  axis frozen (1255 q-hat form)."""
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
sys.path.insert(0, "/home/claude/gkr/dossier_1258/V")
import numpy as np
from scipy.linalg import eigh, solve
from lib1258 import m, U, Pr, KU, Mm, X, idx, x, Vn, up, lam, w, u, mineig
import lib_dipole as LD

wb = U.yb(X)                 # baryon field / a0 (Plummer)
wt = w + wb                  # total field / a0 (charge + baryons) = |a| c^2 / a0
Bc = U.B
N = m.N

FORMS = {
    '1':        lambda s: np.ones_like(s),
    's2/(1+s2)': lambda s: s**2 / (1 + s**2),
    '1-exp(-s2)': lambda s: 1 - np.exp(-s**2),
    's/(1+s)':  lambda s: s / (1 + s),
}


def Fw(form, ws, field=None):
    f = wt if field is None else field
    if form == '1' or ws == 0:
        return np.ones_like(f)
    return FORMS[form](f / ws)


def psi_stiff():
    """B-free stiffness on nodes 1..N (psi_0 = 0): int x^2 psi'^2 + 2 int psi^2 + 2 Xbox psi_N^2"""
    K = np.zeros((N, N))
    Wg = m.Wg
    for j in range(N):            # cell j: nodes j, j+1 -> unknowns j-1, j
        a_, b_ = j - 1, j
        if a_ >= 0: K[a_, a_] += Wg[j]
        K[b_, b_] += Wg[j]
        if a_ >= 0:
            K[a_, b_] -= Wg[j]; K[b_, a_] -= Wg[j]
    xn = X[1:]
    K[np.diag_indices(N)] += m.Vn[1:] * 2 / xn**2
    K[N - 1, N - 1] += 2 * X[-1]
    return K

KPSI = psi_stiff()


def block(kp, form='1', ws=0.0, s=1.0, field=None):
    """effective l=1 operator on U (nodes 1..N-1). s=None -> frozen axis."""
    F = Fw(form, ws, field)[idx]
    A = KU + np.diag(Vn * 2 * kp * F / x**2)
    if s is None:
        return A
    ff = wt if field is None else field
    c = -Vn * 2 * kp * F * up[idx] / (x**2 * ff[idx])        # U-psi coupling (nodes 1..N-1)
    Bm = np.zeros((N - 1, N)); Bm[np.arange(N - 1), np.arange(N - 1)] = c
    Cm = s * Bc * KPSI.copy()
    Cm[np.arange(N - 1), np.arange(N - 1)] += Vn * 2 * kp * F * up[idx]**2 / (x**2 * ff[idx]**2)
    return A - Bm @ solve(Cm, Bm.T, assume_a='sym')


def R_of(S):
    """curvature R = Q[U]/N for the note's transport U = -u' xi (section 17)"""
    xi = LD.xi_note(x)
    Ut = -up[idx] * xi
    Nn = np.sum(Vn * Ut**2 / x**2 * x**2) if False else None
    # N = int x^2 u'^2 xi^2 dx (lumped on nodes)
    Nn = np.sum(Vn * up[idx]**2 * xi**2)
    return Ut @ S @ Ut / Nn
