"""V1263 Q2: ellipticity of the lapse (Newtonian potential) equation with the added term.
Static weak field, reduced units: energy density (B/2)|w|^2 + (k/2) G^2 f(w), G = |grad u| (1/L), w = grad(Phi)/a0.
f = sin^2(theta) (F=1) or f = |w x e|^2/(w^2+s^2) (F = s2/(1+s2) form).  The Phi equation is elliptic iff the Hessian
B I + (k/2) G^2 Hess f is positive definite (same condition as AQUAL: d(mu x)/dx > 0).  Worst case over w."""
import sys; sys.dont_write_bytecode = True
import numpy as np
from lib1263 import up, idx, x, U, Bc, wt
def hess_min(fun, w, h=1e-5):
    H = np.zeros((2, 2))
    for i in range(2):
        for j in range(2):
            e_i = np.eye(2)[i] * h; e_j = np.eye(2)[j] * h
            H[i, j] = (fun(w + e_i + e_j) - fun(w + e_i - e_j) - fun(w - e_i + e_j) + fun(w - e_i - e_j)) / (4 * h * h)
    return np.linalg.eigvalsh(H)[0]
fsat = lambda wv: wv[1]**2 / (wv @ wv + 1.0)       # s = 1, axis e = (1,0)
c0 = 0.0
for R in np.linspace(0.05, 5, 120):
    for th in np.linspace(0, np.pi / 2, 91):
        c0 = max(c0, -hess_min(fsat, R * np.array([np.cos(th), np.sin(th)])))
print(f'saturated form: min Hess f = -c0/s^2 with c0 = {c0:.4f}')
fone = lambda wv: wv[1]**2 / (wv @ wv)
print(f'F=1 check at |w|=1, theta=pi/2: min Hess = {hess_min(fone, np.array([1e-9, 1.0])):.4f} (expected -2)')
r = x * U.Lkpc; G2 = up[idx]**2
Gmax = np.sqrt(G2.max())
print(f'max |u\'| on profile D = {Gmax:.3f} /L at r = {r[np.argmax(G2)]:.0f} kpc')
for k in (0.5, 1.0, 2.0):
    s_ell = np.sqrt(k * Gmax**2 * c0 / (2 * Bc))
    print(f'k={k}: saturated form elliptic for all misalignments iff a_s > {s_ell:.3e} a0')
    # F = 1: lost where B w^2 < k G^2 (at theta = pi/2)
    bad = (Bc * wt[idx]**2 < k * G2)
    if bad.any():
        print(f'      F=1: ellipticity lost (for theta > pi/4 .. pi/2) on {r[bad].min():.0f}-{r[bad].max():.0f} kpc of profile D')
    # aligned state (theta = 0): Hessian B + k G^2 / w^2 > 0 always
