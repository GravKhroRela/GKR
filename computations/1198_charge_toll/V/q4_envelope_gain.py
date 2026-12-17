"""Q4 diagnostic: rotor gain G_ouv*U in the deficit envelope compared with Pi_coex, and the law ratio there if closed."""
import numpy as np
from core import *

for M200 in [1e10, 1e11, 1e12, 3.2e12, 1e13]:
    H = Halo(M200)
    print("\nM200=%.1e R500=%.1f R200=%.1f" % (M200, H.R500, H.R200))
    print("%8s %9s %7s %11s %11s %11s %12s %10s" % ("r/R200", "r kpc", "h/p", "G_ouv", "G U/Pi_coex", "rho_c", "dmu_max=GU/rho", "pred/law closed"))
    for x in [0.005, 0.01, 0.02, 0.05, 0.1, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0]:
        r = np.array([x * H.R200]); b, h, p = H.fields(r)
        Gq = gain_open(b, h, p)[0]; rc = H.rho_c(r)[0]
        print("%8.3f %9.2f %7.3f %11.3e %11.3e %11.3e %12.3e %10.3f"
              % (x, r[0], h[0] / p[0], Gq, Gq * U / PI_COEX, rc, max(Gq * U - PI_COEX, 0) / rc, (b[0] + h[0]) / (b[0] + p[0])))
