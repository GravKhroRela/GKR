"""Q1: scale independence of the spontaneous threshold and role of core / truncation."""
import numpy as np
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
from core import *

# K_spont for a cored isothermal, costs neglected -> use pure gain term: set via V small (cost V^2/sig*^2)
print("A0 =", A0)
for V in [10.0, 20.0]:
    for rc in [0.1, 1.0]:
        for x in [10, 30, 100, 1e3, 1e4, 1e5]:
            o = cored_iso(V, rc, x * rc, n=1500)
            # remove penalty D and costs for the pure Q1 statement
            o.Aloc = -o.rho * SIGS**2; o.A = o.Aloc.copy()
            Ks = o.K_spont()
            Vth_inf2 = 2 * G * Ks / (np.pi * SIGS**2)   # V_th(K) for infinite x
            ratio = V**2 / Vth_inf2                     # = V_th(x)^2/V_th(inf)^2 at this K
            approx = 1 + 4 * np.pi**2 / np.log(x)**2
            print(f"V={V:5.1f} rc={rc:4.1f} R/rc={x:8.0f}  K_spont={Ks:.4e}  V^2/V_inf^2(K)={ratio:6.3f}  approx 1+4pi^2/ln^2={approx:6.3f}")
