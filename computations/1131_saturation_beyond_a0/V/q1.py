"""Q1 checks: rotor saturation, U1'(a0), partition by energy minimisation, counter-polarisation sign."""
import numpy as np
from scipy.optimize import minimize_scalar, brentq
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

B = 6 * A0
print(f"a0 = {A0:.1f} (km/s)^2/kpc ; U1(a0)/a0^2 = {float(U1(A0))/A0**2:.6f} (13/6 = {13/6:.6f})")
print(f"rho_sat = 13 a0^2/(24 pi G sig*^2) = {RHO_SAT:.4e} Msun/kpc^3 = {RHO_SAT/1e9:.4e} Msun/pc^3")

# 1. rotor polarisation d(y) = -G2L'(y) = D2L(y) saturates at 1/6 (p = a0) only as y -> infinity
for y in [1, 10, 100, 1e3, 1e4]:
    D = y * (np.sqrt(1 + 9 * y * y) - 3 * y)
    print(f"  y = {y:8.0f}: rotor polarisation p/a0 = 6 D = {6*D:.8f} ; field g/a0 = {6*(2*y - D):.3e}")

# 2. U1'(p) -> infinity as p -> a0 (support acceleration)
for x in [0.9, 0.99, 0.999, 0.99999]:
    s = np.sqrt(1 - x)
    print(f"  p/a0 = {x}: U1'(p)/a0 = {float(U1p(x*A0))/A0:.4e} ; asymptote 2/s = {2/s:.4e}")
# consistency: U1'(psi_ph(g)) = g
for gN in [0.1 * A0, A0, 10 * A0, 100 * A0]:
    g = law_g_from_gN(gN)[0]
    q = g - gN
    print(f"  gN/a0 = {gN/A0:6.1f}: g/a0 = {g/A0:.4f}, q/a0 = {q/A0:.5f}, U1'(q)/g = {float(U1p(q))/g:.6f}")

# 3. partition at fixed charge field q (>= a0): cost U1(p_s), free part costs 0, the gravitational
#    energy -g.q of the charge is the same whatever the label -> minimiser p_s = 0.
for q in [1.0 * A0, 1.5 * A0, 3 * A0]:
    res = minimize_scalar(lambda ps: float(U1(ps)), bounds=(0, A0), method='bounded')
    print(f"  q/a0 = {q/A0}: min over p_s in [0, min(q,a0)] of U1(p_s) -> p_s/a0 = {res.x/A0:.2e} (all free)")
# with the article's generator -g p_s + U1(p_s) (supported charge's position varied):
for g in [2 * A0, 5 * A0, 20 * A0]:
    res = minimize_scalar(lambda ps: -g * ps + float(U1(ps)), bounds=(0, A0 * (1 - 1e-12)), method='bounded')
    print(f"  generator -g p + U1(p), g/a0 = {g/A0}: p_s/a0 = {res.x/A0:.5f} (< 1: finite support = g)")

# 4. counter-polarisation of the vacuum to cap |X| at a0: P_vac = -(1 - a0/q) P_c in spherical symmetry
#    n_vac = -div P_vac ; check sign for an NFW cluster centre (M200 = 1e15)
n = NFW(1e15)
r = np.logspace(-1, np.log10(r_qa0(n)) - 1e-3, 400)
q = FC * n.g(r)
Pvac_r = (1 - A0 / q) * q          # radial component magnitude (x 4piG) of -(P_c) ... P_c points inward
# P_c = -(q/4piG) rhat ; P_vac = +(1 - a0/q)(q/4piG) rhat = (q - a0)/(4piG) rhat
# n_vac = -div P_vac = -(1/r^2) d/dr [ r^2 (q - a0) ] / 4piG
f = r**2 * (q - A0)
nvac = -np.gradient(f, r) / r**2 / (4 * np.pi * G)
print(f"  counter-polarisation (1e15): n_vac/rho_c ranges {np.min(nvac/(FC*n.rho(r))):.3f} .. "
      f"{np.max(nvac/(FC*n.rho(r))):.3f} -> negative everywhere: {np.all(nvac < 0)} (forbidden by mu_vac, n_vac >= 0)")
# analytic: n_vac = a0/(2 pi G r) - rho_c ; enclosed vacuum mass = -(q - a0) r^2 / G
rn = brentq(lambda x: A0 / (2 * np.pi * G * x) - FC * n.rho(x), 1e-3, r_qa0(n))
ra = r_qa0(n)
print(f"  1e15: n_vac < 0 for r < {rn:.1f} kpc (q = a0 at {ra:.0f} kpc); enclosed vacuum mass at 50 kpc = "
      f"{-(FC*n.g(50)-A0)*50**2/G:.3e} Msun (charge there {FC*n.M(50):.3e})")
