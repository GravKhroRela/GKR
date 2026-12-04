"""817-V D2 : numerical check of the analytic derivation.
E(q;1) = 2B^2(y d + G~(y)) - (g_b + p_c) q - (1/2)[(q+p_c)^2 + q^2 + p_c^2], d = (q+p_c)/B, y = d/sqrt(1-6d)  (paper l.145, l.294 ; 816 : +self)
Branch q = 0 (p_c > g_D) : E_eff(1) = 2B^2(y d + G~) - p_c^2 ; to be compared with -dP + g_b g_D at p_c = g_D, and positivity."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from base817 import *

def Gt(y):
    s = np.sqrt(1 + 9 * y * y)
    return y**3 - (9 * y * y / (s + 1)) * (s * s + s + 1) / 27.0

def E1_q0(pc):
    d = pc / B; y = d / np.sqrt(1 - 6 * d)
    return 2 * B**2 * (y * d + Gt(y)) - pc**2

def E1_min(gb, pc, n=200001):
    """direct minimisation over q >= 0 (positivity constraint), c_self = 1"""
    P = np.linspace(pc, A0 * (1 - 1e-9), n); q = P - pc
    d = P / B; y = d / np.sqrt(1 - 6 * d)
    E = 2 * B**2 * (y * d + Gt(y)) - (gb + pc) * q - 0.5 * (P**2 + q**2 + pc**2)
    k = np.argmin(E); return E[k], q[k]

print(" g_b/a0 | p_c/g_D | direct E_min/(a0^2) | q* /g_D | formula (-dP+g_b p_c if p_c<=g_D ; branch q=0 otherwise) | E>0 ?")
for x in [0.01, 0.1, 1.0, 10.0]:
    gb = x * A0; dP, gD, _ = law(gb); dP, gD = dP[0], gD[0]
    for r in [0.5, 0.9, 1.0, 1.2, 2.0, 3.0]:
        pc = r * gD
        if pc >= A0: continue
        E, q = E1_min(gb, pc)
        form = (-dP + gb * pc) if r <= 1 else E1_q0(pc)
        print(f" {x:6.2f} | {r:4.2f} | {E/A0**2:+.6e} | {q/gD:6.4f} | {form/A0**2:+.6e} | {'oui' if E > 0 else 'non'}")
