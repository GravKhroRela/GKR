"""Autres - minimal Vf for which the law state has an inner shell that returns spontaneously (no Pi0 term,
r < 10 r_M), and deep-regime coexistence ceiling Vf = sqrt(2) sig*."""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1229/V')
import numpy as np
from scipy.optimize import brentq
from lib1229 import *
from v7_return_massive import law_profile

def margin(Vf, a_over_rM, which):
    Mb = Vf**4 / (G * A0); rM = np.sqrt(G * Mb / A0)
    r = np.logspace(np.log10(0.05 * rM), np.log10(10 * rM), 5000)
    q, rho, gb = law_profile(Mb, a_over_rM * rM, r)
    cost = V(q) if which == "ret" else U1(q)
    return np.max(cost / FOURPIG - SIGS**2 * rho)
for aa in [0.0, 0.05, 0.1, 0.2]:
    Vr = brentq(lambda v: margin(v, aa, "ret"), 300, 1500, xtol=0.5)
    print(f"Hernquist a = {aa:4.2f} r_M : inner returning shell for Vf > {Vr:6.1f} km/s ({Vr/SIGS:.2f} sig*)")
# deep-regime coexistence: cost/gain -> Vf^2/(2 sig*^2) at large x (point mass)
for Vf in [300, 340, 351, 360, 400]:
    Mb = Vf**4 / (G * A0); rM = np.sqrt(G * Mb / A0)
    r = np.array([20, 50, 100]) * rM
    rr = np.logspace(np.log10(10 * rM), np.log10(200 * rM), 3000)
    q, rho, gb = law_profile(Mb, 0.0, rr)
    i = [np.argmin(abs(rr - x)) for x in r]
    print(f"Vf={Vf}: coexistence cost/gain at 20,50,100 r_M =", np.round((U1(q[i]) / FOURPIG) / (SIGS**2 * rho[i]), 3),
          " ; Vf^2/2sig*^2 =", round(Vf**2 / (2 * SIGS**2), 3))
