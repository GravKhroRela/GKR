"""1230 / V - Q2: wall balance of the Milky Way with the penalty of track A.
Generalised identity (linear penalty c(r) lam, any c(r) >= 0):
    F_A = int c(r)|lam'| dr + 2K_u int u'^2/r dr + C - J_c = 0  for a stationary sphere.
Profiles c(r):
  v27   : relaxed clock, Pi0 lam/(1+lam), contributes Pi(lam_c) = Pi0/2 (validation against 1216)
  ideal : c = 0 everywhere (best case of A: the penalty vanishes wherever the wall is)
  A2    : c = 0 inside R_ta, Pi0 outside (smooth step over 300 kpc)  (matter flow smoothed on ~Mpc)
  A1    : c = 0 inside R_sp (virialised, mean flow 0), Pi0 (theta/3H)^2 from LCDM spherical infall outside
Family: lam = 1 for r < r0 (law charge, N = M_law(180 kpc)), C^2 step of width w. Cold charge in exact equilibrium.
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1230/V')
import numpy as np
from scipy.optimize import brentq
from lib1230 import *

# ---- radii of the Milky Way ----
for M200 in [1.0e12, 1.2e12, 1.5e12]:
    H = NFW(M200)
    r200m = brentq(lambda r: H.M(r) / (4 / 3 * np.pi * r**3) - 200 * OM * RHOCRIT0, 50, 2000)
    print(f"MW NFW M200c = {M200:.1e}: R200c = {H.R200:.0f} kpc, c = {H.c:.1f}, r200m = {r200m:.0f} kpc, "
          f"1.4 r200m (splashback, Deason+20 scaling) = {1.4*r200m:.0f} kpc, 0.6 r200m (inner caustic) = {0.6*r200m:.0f} kpc")
print("measured: MW edge 292 +- 61 kpc (Deason+20); LG zero-velocity radius 0.96 +- 0.03 Mpc (Karachentsev+09); r_ex = 180 kpc")

# ---- spherical infall profile theta(r) around a halo (shells outside splashback, no crossing) ----
dta = brentq(lambda d: shell_today(d)[1], 0.8, 1.5, xtol=1e-7)
Dta = shell_today(dta)[0]
def infall_profile(eps, dmax=1.62):
    ds = np.linspace(0.05, dmax, 160)
    out = np.array([shell_today(d) for d in ds])
    Dl, fl = out[:, 0], out[:, 1]
    x = (ds / dta)**(-1 / eps) * 1.0                      # M / M_ta
    r = (x * Dta / Dl)**(1 / 3)                            # r / R_ta
    o = np.argsort(r); r, Dl, fl = r[o], Dl[o], fl[o]
    th = np.gradient(r**3 * fl, r) / r**2 / 3.0            # theta / (3 H0)
    return r, Dl, fl, th
print(f"\nLCDM spherical infall (Delta_ta = {Dta:.2f} rho_m; shells before crossing). theta/3H vs r/R_ta:")
prof = {}
for eps in [0.5, 1.0]:
    r, Dl, fl, th = infall_profile(eps)
    prof[eps] = (r, th)
    print(f"  eps = {eps}:  r/R_ta   Delta    v/(H0 r)   theta/3H   (theta/3H)^2")
    for rr in [0.25, 0.35, 0.5, 0.7, 0.85, 1.0, 1.3, 2.0, 3.0]:
        i = np.argmin(np.abs(r - rr))
        print(f"            {r[i]:5.2f}  {Dl[i]:7.1f}   {fl[i]:+7.3f}   {th[i]:+7.3f}   {th[i]**2:8.3f}")
    i0 = np.where(np.diff(np.sign(th)))[0]
    print(f"            theta = 0 at r/R_ta = {', '.join(f'{r[j]:.3f}' for j in i0)};  min theta/3H = {th.min():+.2f} at r/R_ta = {r[np.argmin(th)]:.2f}")

RTA, RSP = 960.0, 400.0
def c_A1(r, eps=1.0):
    rr, th = prof[eps]
    x = np.asarray(r) / RTA
    val = np.interp(x, rr, th**2, left=th[0]**2, right=1.0)
    return np.where(np.asarray(r) < RSP, 0.0, PI0 * val)
def c_A2(r):
    t = np.clip((np.asarray(r) - RTA) / 300.0, 0, 1)
    return PI0 * t**2 * (3 - 2 * t)
c_ideal = lambda r: np.zeros_like(np.asarray(r, float))

print(f"\nWall balance, units of PI0 = {PI0_SI:.3e} J/m^3. R_ta = {RTA:.0f} kpc, R_sp = {RSP:.0f} kpc (A1).")
print(" r0    w   R_h  | B(K_u)    C     J_c   | F_ideal  check  | F_v27=ideal+0.5 | Pi_A2  F_A2 | Pi_A1(eps=1) F_A1 | Pi_A1(eps=.5) F_A1")
rows = []
for r0 in [180.0, 250.0, 300.0]:
    for w in [25.0, 100.0, 300.0, 600.0]:
        o = wall_balance(r0, w, c_ideal)
        a2 = wall_balance(r0, w, c_A2)
        a1 = wall_balance(r0, w, c_A1)
        a1b = wall_balance(r0, w, lambda r: c_A1(r, 0.5))
        rows.append((o, a2, a1))
        print(f" {r0:4.0f} {w:4.0f} {o['Rh']:5.0f} | {o['B']/PI0:7.3f} {o['C']/PI0:6.3f} {o['Jc']/PI0:6.3f} | {o['F']/PI0:7.3f} {o['FJ']/PI0:7.3f} |"
              f"     {o['F']/PI0+0.5:7.3f}     | {a2['PiA']/PI0:5.2f} {a2['F']/PI0:6.2f} |   {a1['PiA']/PI0:6.2f}  {a1['F']/PI0:6.2f}   |   {a1b['PiA']/PI0:6.2f}  {a1b['F']/PI0:6.2f}")
print("\n(1216 reference, v27 penalty: F = 76.37, 17.31, 4.44, 1.83 (r0=180) ; 54.54, 12.69, 3.60, 1.63 (r0=250))")

print("\nWidest walls that stay inside the bound region (end r0 + w <= R_ta), and the no-wall limit (ideal A):")
for r0, w in [(180, 780), (200, 760), (250, 710), (180, 2000), (180, 5000), (180, 20000)]:
    o = wall_balance(float(r0), float(w), c_ideal)
    a1 = wall_balance(float(r0), float(w), c_A1)
    print(f"  r0 = {r0:4d}, w = {w:6d} (R_h = {r0+w/2:7.0f}):  B = {o['B']/PI0:.3f}  C = {o['C']/PI0:.4f}  F_ideal = {o['F']/PI0:.3f} PI0 ;"
          f"  A1: Pi_A = {a1['PiA']/PI0:.3f}, F = {a1['F']/PI0:.3f}")
