"""Q1 complement: could a diluted open state pay the toll by itself (rotor gain once h < p)?
At the point of max h/p, dilute the charge by D (h -> D h, rho_c -> D rho_c, thermal toll dmu = sigma^2 ln(1/D)).
Condition for the diluted region to stay open with engine (b) alone: G_ouv(b, D h) U >= D rho_c dmu (Pi = 0, most favourable)."""
import numpy as np
from core import *
for lab, H in [("1e11", Halo(1e11)), ("1e12", Halo(1e12)), ("3e12", Halo(3e12)), ("ell 2e12", halo_from_M500(2e12)), ("ell 5e12", halo_from_M500(5e12))]:
    r = np.geomspace(1e-2 * H.R500, 2 * H.R200, 600)
    b, h, p = H.fields(r)
    i = np.argmax(h / p)
    s2 = H.Vc2(r[i]) / 2; rc = H.rho_c(r[i])
    print("%-9s r=%.1f kpc b=%.4f h=%.4f p=%.4f h/p=%.3f sigma=%.0f" % (lab, r[i], b[i], h[i], p[i], h[i] / p[i], np.sqrt(s2)))
    for D in [1.0 / (h[i] / p[i]) * f for f in [1.05, 1.0, 0.95, 0.9, 0.8, 0.6]]:
        hd = D * h[i]
        Gq = gain_open(np.array([b[i]]), np.array([hd]))[0] * U
        dmu = s2 * np.log(1 / D)
        print("    D=%.3f (h/p after = %.3f): G_ouv U = %.3e  vs  toll cost D rho_c dmu = %.3e  -> %s"
              % (D, hd / p[i], Gq, D * rc * dmu, "pays" if Gq >= D * rc * dmu else "does not pay"))
