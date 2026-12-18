"""1215 / V - Q1: set-up time of the law and its reach (Milky Way), convexity margin with G vs G_N.

Linear response of the polarised charge about the law (my derivation): a radial displacement xi of the charge
changes the enclosed charge by -4 pi r^2 rho xi, so delta q = -4 pi G rho xi and the net force per unit mass
(-g_b + calV'(q)) changes by -calV''(q) 4 pi G rho xi:  omega_par^2 = 4 pi G rho_c calV''(q).
Deep regime: rho_c = V_f^2/(4 pi G r^2), calV'' = 2q/a0, q = V_f^2/r  =>  omega_par^2 = 2 G M_b / r^3 exactly (BTFR).
So sqrt(2 r^3/G M_b) = 2/omega_par = P_par/pi.
"""
import numpy as np
from scipy.optimize import brentq
from lib1215 import *

g = SAMPLE[2]
def omega(r):
    q = q_law(g.gb(r))[0]
    return np.sqrt(FOURPIG * g.rho_law(r)[0] * Vpp(q))

print(f"{g.name}: M_b={g.Mb:.1e}, V_f={g.Vf:.1f}")
print("   r    sqrt(2r^3/GMb)  2/omega(exact)  P_par=2pi/omega   [Gyr]")
for r in [50, 100, 150, 200, 300]:
    tff = np.sqrt(2 * r**3 / (G * g.Mb)) * GYR
    w = omega(r)
    print(f" {r:4d}   {tff:8.2f}       {2/w*GYR:8.2f}        {2*np.pi/w*GYR:8.2f}")
for T in [10.0, 13.8]:
    r1 = brentq(lambda r: np.sqrt(2 * r**3 / (G * g.Mb)) * GYR - T, 10, 2000)
    r2 = brentq(lambda r: 2 * np.pi / omega(r) * GYR - T, 10, 2000)
    print(f" t = {T:4.1f} Gyr: reach with sqrt(2r^3/GMb) = {r1:5.0f} kpc ; with one period P_par = {r2:5.0f} kpc")

print("\nConvexity margin if the criticality used the bare G (1213: eps = -alpha_hat/2 ~ -3e-6 to -5e-6):")
for eps in [3e-6, 5e-6]:
    qc = brentq(lambda q: Vpp(q) - eps, 1e-12, A0 / 2)
    rc = np.sqrt(G * (g.Mb + g.Mc) / qc)
    print(f"  |eps|={eps:.0e}: calV''(q) < |eps| for q < {qc/A0:.2e} a0 = {qc/A0*1.13e-10:.1e} m/s^2 (r > {rc/1e3:.0f} Mpc for the MW); with 4piG_N: exact")
