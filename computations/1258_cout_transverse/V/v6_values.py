"""V1258 - Q3/Q4: values at the weak-coupling k_perp (A/planar: 1), rigid axis = q^, profile D."""
import warnings; warnings.filterwarnings('ignore')
from lib1258 import *
A = Pr.R_analytic()
xx = np.linspace(1e-3, 6, 200001); u1 = Pr.us(xx, 1); Xi = LD.xi_note(xx)
I2 = np.trapezoid(u1**2 * Xi**2, xx)
for kp in (0.0, 0.286, 1.0, 1.1):
    R = A['R'] + 2 * kp * I2 / A['N']
    print(f'k_perp={kp:5.3f}: R(note xi) = {R:+.4f} ; min H1 uniform = {mineig(block(kp, None, 0)):+.5f} ; '
          f'weight u^2 = {mineig(block(kp, None, 0, wp="u2")):+.5f} ; weight lam = {mineig(block(kp, None, 0, wp="lam")):+.5f} ; '
          f'satellite margin factor <= {1+2*kp/3:.2f}')
print(f'K_perp = k_perp K_u: k_perp=1 -> {1.0*4e29:.1e} J/m ; threshold 0.286 -> {0.286*4e29:.2e} J/m')
