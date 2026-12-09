"""V1089: validation of law solver and projection (point mass, SIS, truncation)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else ".")
import numpy as np
from v1089_core import *

# law: Newtonian and MOND limits, residual
for gb in [1e-14, 1e-12, 1e-11, 1e-10, 1e-9, 1e-7]:
    q = q_of_gb(gb)
    print(f"gb={gb:.1e} q={q:.4e} q/sqrt(a0 gb)={q/np.sqrt(A0*gb):.4f} q/a0={q/A0:.4f} resid={(U1p(q)-q-gb)/gb:.1e}")
# kappa vs numerical derivative of U1'
p = 0.3 * A0; h = 1e-6 * A0
print("kappa check", kappa(p), (U1p(p + h) - U1p(p - h)) / (2 * h))


class PointMass(Model):
    def dMdr(self, r): return 0.0
    def M3(self, r): return self.Mgal


class SIS(Model):
    def __init__(self, V, rt): self.V = V; self.r_stop = rt; self.r_trunc = rt; self.Mgal = 0
    def dMdr(self, r): return self.V ** 2 / G if r <= self.r_stop else 0.0
    def M3(self, r): return self.V ** 2 * min(r, self.r_stop) / G


M = 1e11 * MSUN
for R in [0.05, 0.3, 1.0]:
    pm = esd(PointMass(M), R * MPC) / (M / (np.pi * (R * MPC) ** 2))
    V = 2e5
    s = esd(SIS(V, 1e4 * MPC), R * MPC) / (V ** 2 / (4 * G * R * MPC))
    print(f"R={R} Mpc  point-mass ratio={pm:.8f}  SIS(trunc 10 Gpc) ratio={s:.6f}")

# truncation of model 1 (bin 2)
for R in [0.05, 0.3, 1.0]:
    e = [esd(Model(10 ** 10.57 * MSUN, r_trunc=rt * MPC), R * MPC) / SIG_UNIT for rt in (10, 20, 50)]
    print(f"model1 bin2 R={R}: ESD(rt=10,20,50 Mpc) = " + ", ".join(f"{x:.5f}" for x in e))
