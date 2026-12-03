"""817-V controles de base : Delta P fermee vs forme du protocole vs quadrature ; g_c*/g_D (816)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import quad
from base817 import *

print("g_b/a0 | dP ferme/dP protocole - 1 | dP ferme/quadrature - 1 | g_c*/g_D")
for x in [1e-3, 1e-2, 0.1, 1, 10, 100]:
    gb = x * A0
    y = y_of_gN(gb)[0]
    # Delta P_pol = int_0^{g_b} g_D(g') dg'  (pression de polarisation, 797) : quadrature en ln g
    q = quad(lambda t: law(np.exp(t))[1][0] * np.exp(t), np.log(gb) - 40, np.log(gb), epsabs=0, epsrel=1e-12, limit=400)[0]
    dP, gD, g = law(gb)
    print(f"{x:7.3g} | {dP_y(y)/dP_raw(y)-1:+.2e} | {dP[0]/q-1:+.2e} | {dP[0]/gb/gD[0]:.4f}")
