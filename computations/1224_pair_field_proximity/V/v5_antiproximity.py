"""V5: the pushing sign is a pair COST decreasing outward ('anti-proximity').
W = +c(r) X(lam), X = A^2 (analytic) or |A| (cusp), c = eta sig*^2 rho_unlabelled (NFW infall model).
dF = int c'(r) X dr (negative = outward). For LABELLED charge in equilibrium any sig*^2 rho g(lam)
is eliminated by the 1216 identity (charge equation), so only unlabelled, non-equilibrium charge can act (1217)."""
import numpy as np
from lib1224 import *
F1216 = {(180, 100): 17.31, (180, 600): 1.83, (250, 100): 12.69, (250, 600): 1.63, (180, 25): 76.37}
M200, cc = 1.2e12, 10.0
R200 = (3 * M200 / (4 * np.pi * 200 * RHOBAR / 0.262))**(1 / 3); rs = R200 / cc
rho_s = M200 / (4 * np.pi * rs**3 * (np.log(1 + cc) - cc / (1 + cc)))
rho = lambda r: rho_s / ((r / rs) * (1 + r / rs)**2)
print(" r0    w   F1216 | dF/eta: X=A^2   X=|A|  | eta needed (A^2, |A|)")
for (r0, w), F in F1216.items():
    r = np.linspace(1, r0 + w + 3000, 200001)
    u = step_u(r, r0, w); c = SIGS**2 * rho(r)
    dA2 = np.trapezoid(np.gradient(c, r) * A_of(u)**2, r) / PI0
    dA1 = np.trapezoid(np.gradient(c, r) * np.abs(A_of(u)), r) / PI0
    print("%4d %4d  %6.2f |       %+.3f   %+.3f  |   %.1f   %.1f" % (r0, w, F, dA2, dA1, F / -dA2, F / -dA1))
print("\nanalytic version = reshaped latent heat of unlabelled charge: -sig*^2 rho [(1-eta) lam + eta lam^2]")
print("birth by linear instability needs (1-eta) sig*^2 rho > U_lam(0): birth density x 1/(1-eta); none for eta >= 1")
print("cusp version: +c|A| makes u = 0 a cusp minimum wherever unlabelled charge sits -> no birth by instability at all")
