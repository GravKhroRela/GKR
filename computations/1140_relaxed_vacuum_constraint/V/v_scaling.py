"""nu_par, nu_perp at the law vs g/a0; effective ell_v rescaling between galaxies."""
import numpy as np
from scipy.optimize import brentq
Vp = lambda q: 2*q*((1-q)**-0.5 - 1)          # field units a0 = 1
Vpp = lambda q: 2*((1-q)**-0.5 - 1) + q*(1-q)**-1.5
def q_of_g(g):
    return brentq(lambda q: q + Vp(q) - g, 1e-12, 1-1e-14)
print(" g/a0    q/a0   g_b/a0  nu_par  nu_perp")
for g in [0.03, 0.1, 0.23, 0.31, 0.54, 0.83, 1.32, 2.18, 2.27, 3.35, 5.22]:
    q = q_of_g(g)
    print("%6.2f  %6.3f  %6.3f  %6.3f  %6.3f" % (g, q, g-q, Vpp(q), Vp(q)/q))
# rescaling factor of ell_v for a bar with corotation R_CR and field g relative to MW (6.6 kpc, 2.27 a0)
qmw = q_of_g(2.27)
print("\nequivalent MW ell_v = ell_v * (6.6/R_CR) * sqrt(nu_MW/nu)  (perp branch; par branch in brackets)")
for g, R in [(2.27, 6.6), (3.35, 4.8), (5.22, 4.8), (3.35, 8.0), (5.22, 8.0), (1.32, 4.8), (0.54, 4.8), (0.31, 4.8), (3.65, 3.0)]:
    q = q_of_g(g)
    fperp = (6.6/R)*np.sqrt((Vp(qmw)/qmw)/(Vp(q)/q)); fpar = (6.6/R)*np.sqrt(Vpp(qmw)/Vpp(q))
    print("  g/a0=%.2f R_CR=%.1f: factor perp %.2f [par %.2f]" % (g, R, fperp, fpar))
