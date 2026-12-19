"""Q5/Q6 - controls and scalings.
(a) dwarf: deficit of its wall (own baryons, own inventory) vs flame push with its own (Fakhouri) accretion;
(b) group 1.2e13: flame push at 0.24 R500 and R500 (order of magnitude);
(c) filaments: anisotropic inflow, local enhancement factor needed;
(d) satellites: step acceleration sig*^2 |lam'| inside a wall vs internal gravity of dSph (same force, flame or not);
(e) mass scaling of the push at fixed R/R200.
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1231/V")
import numpy as np
from lib1231 import G, PI0, SIGS, FB, NFW, Mdot_F10, v_infall, push_flux, dv_step, GYR, wall_balance, q_law
from lib1230 import Hernquist

print("(a) dwarf M_b = 3e9 (r_ex = 107 kpc per v27), halo M200 ~ 1e11:")
dw = Hernquist(3e9, 1.5)
rex = 107.0
N = rex**2 * q_law(dw.gb(rex)) / G
Hd = NFW(1e11)
for r0, w in [(107, 25), (107, 100), (107, 300), (107, 600)]:
    d = wall_balance(r0, w, lambda r: 0 * r, N=N, bar=dw)
    F = d['F'] / PI0 + 0.5
    Rh = d['Rh']
    pm = [push_flux((1 - FB) * Mdot_F10(1e11, k), Rh, v_infall(Hd, Rh, r_ta=400.)) / PI0 for k in ("median", "mean")]
    print(f"   r0={r0} w={w}: R_h={Rh:.0f}, F={F:.2f} PI0, push(one way) = {pm[0]:.3f}-{pm[1]:.3f} PI0, ratio <= {2*pm[1]/F:.3f} (two ways)")

print("\n(b) group M200 = 1.2e13 (wall at 0.24 R500 in the v27 selection):")
Hg = NFW(1.2e13)
R500 = Hg.R_delta(500)
for R in (0.24 * R500, R500, Hg.R200):
    Mc = (1 - FB) * Mdot_F10(1.2e13, "mean")
    print(f"   R={R:6.1f} kpc: push (Fakhouri mean, stream continued inward, one way) = {push_flux(Mc, R, v_infall(Hg, R, r_ta=2200.))/PI0:.2f} PI0"
          f" ; sig*^2 rho_tot = {SIGS**2*Hg.rho(R)/PI0:.1f} PI0")

print("\n(c) filaments: if a fraction f of Mdot arrives through a fraction Omega of the solid angle, local push x f/Omega.")
H = NFW(1.2e12)
for R, F in [(300, 3.99), (400, 2.19), (550, 1.32)]:
    p = 2 * push_flux((1 - FB) * Mdot_F10(1.5e12, "mean"), R, v_infall(H, R)) / PI0
    print(f"   R={R}: generous isotropic push {p:.3f} PI0 vs F_min {F}: enhancement f/Omega needed = {F/p:.0f}")

print("\n(d) step acceleration inside the wall, sig*^2 max|lam'| (C^2 step: max|lam'| = (pi/2)(15/8)/w):")
for w in (25, 100, 300, 600):
    a = SIGS**2 * (np.pi / 2) * (15 / 8) / w
    print(f"   w={w:4d} kpc: {a:7.0f} (km/s)^2/kpc  ~ internal gravity of a system with V^2/r: V=20 km/s at r={400/a:.2f} kpc")

print("\n(e) mass scaling of the one-way push at R = 1.5 R200c (Fakhouri mean):")
for M in (1e10, 1e11, 1e12, 1e13, 1e14):
    Hh = NFW(M); R = 1.5 * Hh.R200
    p = push_flux((1 - FB) * Mdot_F10(M, "mean"), R, v_infall(Hh, R, r_ta=4.5 * Hh.R200)) / PI0
    print(f"   M200={M:.0e}: R={R:7.1f} kpc, push = {p:.3f} PI0, sig*^2 rho_tot(R) = {SIGS**2*Hh.rho(R)/PI0:.2f} PI0")
