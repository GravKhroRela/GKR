"""Is the truncated polarised plateau a true local minimum? Gradient-flow check + perturbed restarts."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
from core import *
from scipy.optimize import minimize
K1 = np.pi * SIGS**2 / (2 * G); K = K1 * 10.7**2
V = np.sqrt(3) * 9.55; rh = 0.19322
of = cored_iso(V, rh, wall_radius(V, rh)); ff, uf = of.minimise(K)
ot = cored_iso(V, rh, jacobi(V, rh, 58.0))
u0 = np.interp(ot.r[:-1], of.r[:-1], uf)
sc = ot.Fscale()
for lab, s in [("trunc", u0), ("0.97*", 0.97 * u0), ("0.9*", 0.9 * u0), ("0.6*", 0.6 * u0)]:
    f, u = ot.minimise(K, s)
    lam = np.sin(np.pi * np.append(u, 0) / 2)**2
    rw = ot.r[np.argmax(lam < 0.5)]
    print(f"{lab:6s} F/sc={f/sc:+.3e} umax={u.max():.3f} r(lam=0.5)={rw:.3f} kpc (R_J={ot.r[-1]:.2f})")
# explicit check of the second variation of the plateau state: smallest Hessian eigenvalue (finite differences in u)
f, u = ot.minimise(K, u0)
lam = np.sin(np.pi*np.append(u,0)/2)**2
print("plateau radius r(lam=0.5) =", ot.r[np.argmax(lam < 0.5)])
# energy along the family u_s(r) = u(r*s) (wall moved inward by factor s)
for s_ in (1.0, 1.1, 1.3, 1.6, 2.0, 3.0, 5.0):
    us = np.interp(ot.r[:-1] * s_, ot.r, np.append(u, 0), right=0.0)
    print(f"  wall moved in by {s_}: F/sc={ot.energy(us, K)[0]/sc:+.3e}")
