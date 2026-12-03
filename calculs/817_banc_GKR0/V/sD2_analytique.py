"""817-V D2 : controle numerique de la derivation analytique.
E(q;1) = 2B^2(y d + G~(y)) - (g_b + p_c) q - (1/2)[(q+p_c)^2 + q^2 + p_c^2], d = (q+p_c)/B, y = d/sqrt(1-6d)  (article l.145, l.294 ; 816 : +self)
Branche q = 0 (p_c > g_D) : E_eff(1) = 2B^2(y d + G~) - p_c^2 ; a comparer a -dP + g_b g_D en p_c = g_D, et positivite."""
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
    """minimisation directe sur q >= 0 (contrainte de positivite), c_self = 1"""
    P = np.linspace(pc, A0 * (1 - 1e-9), n); q = P - pc
    d = P / B; y = d / np.sqrt(1 - 6 * d)
    E = 2 * B**2 * (y * d + Gt(y)) - (gb + pc) * q - 0.5 * (P**2 + q**2 + pc**2)
    k = np.argmin(E); return E[k], q[k]

print(" g_b/a0 | p_c/g_D | E_min direct/(a0^2) | q* /g_D | formule (-dP+g_b p_c si p_c<=g_D ; branche q=0 sinon) | E>0 ?")
for x in [0.01, 0.1, 1.0, 10.0]:
    gb = x * A0; dP, gD, _ = law(gb); dP, gD = dP[0], gD[0]
    for r in [0.5, 0.9, 1.0, 1.2, 2.0, 3.0]:
        pc = r * gD
        if pc >= A0: continue
        E, q = E1_min(gb, pc)
        form = (-dP + gb * pc) if r <= 1 else E1_q0(pc)
        print(f" {x:6.2f} | {r:4.2f} | {E/A0**2:+.6e} | {q/gD:6.4f} | {form/A0**2:+.6e} | {'oui' if E > 0 else 'non'}")
