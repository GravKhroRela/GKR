"""1218 / V - Q3. Milky Way: add the clock to the 1216 wall identity F = Pi(lam_c) + 2Ku int u'^2/r + C - Jc.

Clock-dependent terms of the static u equation (article, Hamilton appendix):
   lam'(u) [ + (P/2) lam_kh K_bar^2  - (P/2) lam_kh |W[a_K]|^2 ]       (a = g/c^2, a_K = (1+2L)^-1 a)
Integrated against u' along the wall (as 1216 did for Pi'):
   F_K   = int (P/2) lam_kh K_bar^2 |lam'| dr = (1+a)^2 Pi(lam_c)      [>= 0 for ANY K_bar profile; a = 0: the 1216 term]
   F_C   = - int (P/2) lam_kh (g/c^2)^2 (1+2L)^-2 |lam'| dr = - Pi0 int g^2/(9 H^2 c^2) |lam'| dr   (outward)
   new clock terms relative to 1216:  dF = Pi(lam_c)[(1+a)^2 - 1] + F_C  (+ L_TPsi, <= 1e-13 Pi0, v2)
Global compression a = A/K0 ~ f/(2-f), f = volume filling fraction of polarisable domains.
"""
import numpy as np
from lib1218 import *

F1216 = {(180, 25): 76.37, (180, 100): 17.31, (180, 300): 4.44, (180, 600): 1.83,
         (250, 25): 54.54, (250, 100): 12.69, (250, 300): 3.60, (250, 600): 1.63}   # V_1216 v3 table (units Pi0)
B1216 = {(180, 25): 72.298, (180, 100): 15.188, (180, 300): 3.583, (180, 600): 1.255,
         (250, 25): 53.009, (250, 100): 11.623, (250, 300): 2.937, (250, 600): 1.085}

# filling fraction estimate: MW domain mean density
for Rh in (480, 550):
    rho_dom = (NLAB + MB) / (4 / 3 * np.pi * Rh**3)
    print(f"MW domain R_h = {Rh}: <rho>/rho_bar_m = {rho_dom/RHOBAR:.0f}")
fs = [0.003, 0.01, 0.02]
print("filling fraction f = f_mass/<rho/rho_bar>, f_mass ~ 0.2-0.5 -> f ~ 0.003-0.02 (taken)\n")

print("  r0     w   R_h | B(V)   B(1216) | F_1216 | F_C (outward)  | dF_comp for f = 0.003 / 0.01 / 0.02 | net new clock / F_1216 | outward clock / F_1216")
for (r0, w), F in F1216.items():
    r = np.unique(np.concatenate([np.linspace(1, r0 + w + 5, 80001), np.geomspace(r0 + w + 5, r0 + w + 3000, 2000)]))
    lam, u, up, lamp = step(r, r0, w)
    B = np.trapezoid(2 * KU * up**2 / r, r) / PI0_gal
    gtot = g_si(gb(r) + G * NLAB / r**2)
    L = LKH * (1 + lam)
    FC = -np.trapezoid(gtot**2 / (9 * H0**2 * c**2) / (1 + 2 * L)**2 * np.abs(lamp), r)
    dcomp = [0.5 * ((1 + f / (2 - f))**2 - 1) for f in fs]
    net = [(d + FC) / F for d in dcomp]
    print(f" {r0:4d} {w:5d} {r0+w/2:5.0f} | {B:6.3f} {B1216[(r0,w)]:6.3f} | {F:6.2f} | {FC:+.2e}     |"
          f"  {dcomp[0]:+.4f} {dcomp[1]:+.4f} {dcomp[2]:+.4f}        | {net[0]:+.1e} .. {net[2]:+.1e}   |  {abs(FC)/F:.1e}")

print("\nClock K-sector push on the wall (already in F_1216 as Pi(lam_c)): (1+a)^2 Pi(1) = %.3f-%.3f Pi0, INWARD." % tuple(0.5*(1+f/(2-f))**2 for f in (fs[0], fs[-1])))
print("Upper bound for any quasi-static K_bar profile: 0 <= F_K <= int (P/2)lam_kh K_max^2 dlam ; F_K < 0 impossible (K_bar^2 >= 0).")
# what the clock would need to supply
print("Missing gain: broad walls (w=600) F = 1.63-1.83 Pi0, outward clock |F_C| = 1.1-2.1e-7 Pi0 -> fraction ~ 1e-7;"
      " all walls: |F_C|/F <= 2e-7. Net new clock term is INWARD (+1e-3..+1e-2 Pi0).")
