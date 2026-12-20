"""V1258 - Q3/Q4: critical locking gam_c (min H1 = 0) for the orientable axis, profile D, frozen matter."""
import warnings; warnings.filterwarnings('ignore')
from lib1258 import *
print('rigid-axis thresholds: kp* (wp=1) and (wp=u2):')
from scipy.optimize import brentq
for wp in ('1', 'u2', 'lam'):
    kc = brentq(lambda k: mineig(block(k, None, 0, wp=wp)), 0, 20)
    print(f'   wp={wp:3s}: kp* = {kc:.4f}')
print('critical gam (locking (gam/2) w^m g_l |n x w^|^2), Frank kn with g_n=u^2:')
for mexp in (2, 1, 0):
    for kp in (0.5, 1.0):
        for wl in ('u2',):
            row = []
            for kn in (0.0, 0.001, 0.007, 0.03, 0.1):
                g, flo, fhi = crit(lambda G: mineig(block(kp, G, kn, wl=wl, mexp=mexp)), 1e-6, 1e14)
                row.append(g)
            print(f'  m={mexp} kp={kp:.1f} wl={wl}: ' + '  '.join(f'kn={kn}: {g:.3e}' for kn, g in zip((0.0, 0.001, 0.007, 0.03, 0.1), row)), flush=True)
print('Frank alone (gam=0) can it stabilise? kp=1:')
for kn in (0.01, 0.1, 1.0, 10.0, 100.0):
    print(f'   kn={kn}: min H1 = {mineig(block(1.0, 0.0, kn, reg=1e-12)):+.5f}')
