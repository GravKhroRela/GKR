"""Q4: density jump exp(dmu/sigma_w^2) at the inner wall of the open envelope (Pi = 0), and the maximal toll that
keeps any envelope open, dmu_env = max over deficit radii of G_ouv U / rho_c."""
import numpy as np
from core import *
for M200 in [1e11, 1e12, 3.2e12, 1e13]:
    H = Halo(M200)
    r = np.geomspace(0.3 * H.R500, 6 * H.R200, 3000)
    b, h, p = H.fields(r)
    Gq = gain_open(b, h, p) * U
    rc = H.rho_c(r)
    s2 = H.Vc2(r) / 2
    ratio = Gq / rc
    k = np.argmax(ratio)
    print("M200=%.1e: max over envelope of G_ouv U/rho_c = %.1f (km/s)^2 at r=%.0f kpc (%.2f R200), sigma there %.0f km/s"
          % (M200, ratio[k], r[k], r[k] / H.R200, np.sqrt(s2[k])))
    for dmu in [10, 50, 150]:
        op = Gq > rc * dmu
        if op.any():
            j = np.argmax(op)
            print("   dmu=%4d: inner wall at %.0f kpc (%.2f R200; h=p at %.0f kpc), jump exp(dmu/sigma^2) = %.4f"
                  % (dmu, r[j], r[j] / H.R200, r[np.argmax(h < p)], np.exp(dmu / s2[j])))
        else:
            print("   dmu=%4d: no open envelope" % dmu)
