"""V1258 - variant [P]: axis carried by the PAIR amplitude S_x = sin(pi u)/2 (v27: only the wall carries pair amplitude).
Anisotropic part of grad S_x: weight g_p = cos^2(pi u) on k_perp ; axis rigidity weight g_n = sin^2(pi u) = 4 lam (1-lam)."""
import warnings; warnings.filterwarnings('ignore')
from lib1258 import *
from scipy.optimize import brentq
WEIGHTS['cos2'] = np.cos(np.pi * u)**2
WEIGHTS['sin2'] = np.sin(np.pi * u)**2
kc = brentq(lambda k: mineig(block(k, None, 0, wp='cos2')), 0, 50)
print(f'rigid axis, k_perp weighted by cos^2(pi u): k_perp* = {kc:.3f}')
I = np.trapezoid(WEIGHTS['sin2'], X)
print(f'int sin^2(pi u) dx = {I:.4f} -> hedgehog E/E_u = {I:.4f} k_n ; margin allows k_n <= {0.011405/I:.4f}')
for kp in (kc * 1.2, 2.0):
    for kn in (0.0, 0.0092, 2.5 * kp):
        g, _, _ = crit(lambda G: mineig(block(kp, G, kn, wp='cos2', wl='sin2', wn='sin2', mexp=2)), 1e-3, 1e16)
        print(f'  k_perp={kp:.3f} (cos2), k_n={kn:.4f} (sin2), locking w^2 sin2: gam_c = {g:.3e} (gam/B={g/U.B:.2f}) ; hedgehog = {kn*I:.3f} E_u', flush=True)
