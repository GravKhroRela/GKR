"""Q3(c)/Q5: penalty Pi = dlam (P/2) (theta/c)^2 during spherical collapse BEFORE crossing,
assuming the clock is comoving with the charge (K = theta, the Q2 premise).

Top-hat (EdS): R = A(1-cos eta), t = B(eta - sin eta), GM = A^3/B^2.
theta = 3 Rdot/R = (3/B) sin(eta)/(1-cos eta)^2 ; rho = 3/(4 pi G B^2 (1-cos eta)^3)
=> R_eff(eta) = Pi/(f_c rho sigma*^2) = (3/4)(dlam/f_c)(c/sigma*)^2 (1 + cos eta)   [exact, mass/z independent]
Growth of the u mode inside the sphere (Dirichlet at R, lowest mode k = pi/R):
  Gamma^2 = (pi^2 c^2/(2K_u)) [f_c rho sigma*^2 (1 - R_eff) - 2 K_u / R^2]
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from vcommon import *

FC = 0.843
pref = 0.75 / FC * (c / SIG)**2   # R_eff = pref * dlam * (1+cos eta)

# numerical check of the closed form
B = 1.0; Gn = 1.0
for eta in [0.5, 2.0, 3.0, 4.0]:
    th = 3 / B * np.sin(eta) / (1 - np.cos(eta))**2
    rho = 3 / (4 * np.pi * Gn * B**2 * (1 - np.cos(eta))**3)
    lhs = th**2 / rho
    print(f"check eta={eta}: theta^2/rho = {lhs:.6f}, 12 pi G (1+cos eta) = {12*np.pi*Gn*(1+np.cos(eta)):.6f}")

def dlin(eta):
    return 0.15 * (6 * (eta - np.sin(eta)))**(2/3)

N_SEED = 108  # e-folds from quantum seed to u ~ 1 (q0 script)
prefN = np.pi * c * SIG * np.sqrt(3 * FC / (8 * np.pi * G * KU))
print(f"\nN prefactor (no gradient) = {prefN:.4g}")

def window(dlam):
    R0p = pref * dlam
    if R0p <= 0.5: return 0.0, 2*np.pi, R0p
    e1 = np.arccos(1 / R0p - 1)
    return e1, 2 * np.pi - e1, R0p

def N_nograd(dlam):
    e1, e2, R0p = window(dlam)
    f = lambda e: np.sqrt(max(1 - R0p * (1 + np.cos(e)), 0) / (1 - np.cos(e)))
    return prefN * quad(f, e1, e2, limit=400)[0]

def N_grad(dlam, Vta):
    """Vta in m/s (turnaround circular velocity, V_vir ~ sqrt(2) V_ta)."""
    e1, e2, R0p = window(dlam)
    pre = 2 * np.pi * c / (2 * np.sqrt(2) * Vta * np.sqrt(2 * KU))
    def f(e):
        Reff = R0p * (1 + np.cos(e))
        x = FC * 3 * Vta**2 / (2 * np.pi * G) * SIG**2 * max(1 - Reff, 0) / (1 - np.cos(e)) - 2 * KU
        return np.sqrt(max(x, 0))
    return pre * quad(f, e1, e2, limit=400)[0]

print("\n dlam     R_bg(matter)  window eta        t/t_ta window      delta_lin at opening   N(no grad)")
for dlam in [3.8e-7, 1e-6, 3e-6, 1e-5, 1e-4, 1e-3, 1e-2, 3e-2, 1e-1]:
    e1, e2, R0p = window(dlam)
    t1 = (e1 - np.sin(e1)) / np.pi; t2 = (e2 - np.sin(e2)) / np.pi
    print(f" {dlam:7.1e}  {2*R0p:10.3g}   [{e1:.3f}, {e2:.3f}]   [{t1:.3f}, {t2:.3f}]     {dlin(e1):.3f}            {N_nograd(dlam):9.4g}")

dl_close = brentq(lambda lg: N_nograd(10**lg) - N_SEED, -7, 2)
print(f"\ndlam needed so that N(no gradient) < {N_SEED} (quantum seed): dlam > {10**dl_close:.3g}")

# gradient (K_u) threshold at turnaround alone
Vta_min = np.sqrt(8 * np.pi * G * KU / (3 * FC * SIG**2))
print(f"K_u Dirichlet threshold at turnaround: V_ta > {Vta_min/1e3:.1f} km/s (V_vir ~ {np.sqrt(2)*Vta_min/1e3:.1f} km/s)")
print("\nN with K_u gradient (rows dlam, columns V_vir km/s):")
Vv = [30, 50, 70, 100, 150, 200, 300]
print("  dlam    " + "  ".join(f"{v:8d}" for v in Vv))
for dlam in [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 3e-2]:
    row = [N_grad(dlam, v * 1e3 / np.sqrt(2)) for v in Vv]
    print(f"  {dlam:7.1e} " + "  ".join(f"{n:8.3g}" for n in row))
