"""Numeric checks of E'(0), E'(1), Delta (hand derivation) and U1' = p + V'."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from gkr_core import U1, Vp, A0, FPG, SIG, PEN_NAISS, PEN_RET, PEN_COEX, Ep0, Ep1, Delta

rng = np.random.default_rng(1)
for _ in range(3):
    q = rng.uniform(10, 3000); rho = rng.uniform(1, 1e5); pen = rng.uniform(0, 1e8)
    E = lambda l: l * ((U1(np.array([q]))[0] + q**2 / 2) / FPG - rho * SIG**2 + pen) - l**2 * q**2 / (2 * FPG)
    h = 1e-6
    d0 = (E(h) - E(-h)) / (2 * h); d1 = (E(1 + h) - E(1 - h)) / (2 * h)
    f0 = (U1(np.array([q]))[0] + q**2 / 2) / FPG - rho * SIG**2 + pen
    f1 = (U1(np.array([q]))[0] - q**2 / 2) / FPG - rho * SIG**2 + pen
    fD = U1(np.array([q]))[0] / FPG - rho * SIG**2 + pen
    print(f"q={q:.0f}: E'(0) rel err {abs(d0-f0)/abs(f0):.1e}, E'(1) rel err {abs(d1-f1)/abs(f1):.1e}, "
          f"E(1)-E(0) rel err {abs(E(1)-E(0)-fD)/abs(fD):.1e}")
p = np.linspace(1, A0 * 0.999, 7)
h = 1e-5 * p
num = (U1(p + h) - U1(p - h)) / (2 * h)
print("max |U1' - (p+V')|/U1':", np.max(np.abs(num - (p + Vp(p))) / num))
print("U1(a0)/a0^2 =", U1(np.array([A0]))[0] / A0**2, " expected 13/6 =", 13 / 6)
print(f"rho_crit0 = {FPG and 3*0.07**2/(8*np.pi*4.30091e-6):.2f} Msun/kpc^3")
print(f"pen_naiss/sig^2 = {PEN_NAISS/SIG**2:.1f}, pen_coex/sig^2 = {PEN_COEX/SIG**2:.1f}, pen_ret/sig^2 = {PEN_RET/SIG**2:.1f} Msun/kpc^3")
# Penalty Pi(l) = D l/(1+l): Pi'(0)=D, Pi(1)-Pi(0)=D/2, Pi'(1)=D/4
print("Pi'(0):Pi(1):Pi'(1) = 1 : 0.5 : 0.25 ->", 25.1, 25.1/2, 25.1/4)
