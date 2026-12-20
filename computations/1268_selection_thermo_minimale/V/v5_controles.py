"""1268 / V / Q5 : controles des formules fermees proposees.
Lancer : python3 -I -B v5_controles.py > v5_controles_out.txt
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib1268 import *
from v4_couches import theta99

# (1) r_f en regime profond : r_f^2 = V^2 h^3 / (4 pi G zeta32 m^4 (2pi)^{3/2} s_T^3)
G_SI_ = 6.674e-11
for m in [2.5, 3.0]:
    for Mb in [1e9, 1e10, 1e11]:
        V = Vf(Mb); sT = V / np.sqrt(2)
        mk = m * EVKG
        rf2 = (V * 1e3) ** 2 * H_SI ** 3 / (4 * np.pi * G_SI_ * ZETA32 * mk ** 4 * (2 * np.pi) ** 1.5 * (sT * 1e3) ** 3)
        print(f"m={m} Mb={Mb:.0e} : r_f(formule) = {np.sqrt(rf2)/KPC:6.0f} kpc ; r_f(loi exacte) = {r_frontier(Mb, m, sT):6.0f} kpc")
# (2) Theta_99 ~ k g_b/a0
for gb in [1e-5, 4e-5, 1e-4, 1e-3, 1e-2]:
    t, _ = theta99(gb)
    print(f"g_b/a0={gb:.0e} : Theta_99/(g_b/a0) = {t/gb:.5f}")
# (3) 1 - chi_R ~ 3 sqrt(Theta) int_0^inf (1 - tanh z^2) dz
from scipy.integrate import quad
I = quad(lambda z: 1 - np.tanh(z * z), 0, np.inf)[0]
print(f"int_0^inf (1 - tanh z^2) dz = {I:.6f}")
