"""V1258 - B-phase route: field-induced anisotropy E = (c_B K_u/2) w^2 |grad_perp u|^2 (rigid axis q^), threshold c_B."""
import warnings; warnings.filterwarnings('ignore')
from lib1258 import *
from scipy.optimize import brentq
for lab, g in (('w^2', w**2), ('w^2 u^2', w**2 * u**2), ('|w|', np.abs(w))):
    f = lambda c: mineig(KU + np.diag(Vn * 2 * c * g[idx] / x**2))
    c = brentq(f, 1e-3, 1e9)
    print(f'weight {lab:8s}: c_B threshold = {c:.4e}  (c_B/B = {c/U.B:.3f})')
