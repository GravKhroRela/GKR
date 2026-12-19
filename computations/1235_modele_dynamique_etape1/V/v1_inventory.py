"""Q1 - inventory: time scales of the dynamic and instantaneous sectors of the v27 action,
and the adiabaticity of a dynamic version of the stage-II rotors (gyroscopic spin-1/2 sites vs inertial links)."""
import numpy as np
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1235/V")
from lib1235 import *

out = []
p = out.append

p("== Q1: time scales (SI) ==")
ell = ell_wall()
p(f"ell = sqrt(K_u/Pi0) = {ell/KPC:.1f} kpc ; ell/c = {ell/C/YR/1e6:.2f} Myr   (state field u, c_u = c)")
p(f"sqrt(kappa)/c = {np.sqrt(KAPPA)/C/YR:.0f} yr   (cohesion length; inertial rotor links with J_b = kappa)")
p(f"ell_Psi/c = {ELL_PSI/C/YR:.2f} yr   (smoothing W, clock completion C-hat: instantaneous non-local on slices)")
for V, r in [(20e3, 1 * KPC), (200e3, 10 * KPC), (200e3, 200 * KPC)]:
    p(f"dynamical time r/V for V={V/1e3:.0f} km/s, r={r/KPC:.0f} kpc : {r/V/YR/1e6:.3g} Myr")
p(f"Hubble time 1/H0 = {1/H0/GYR:.2f} Gyr")
p(f"Domain growth speed needed (310 kpc in 13 Gyr): {310*KPC/(13*GYR)/1e3:.1f} km/s")

p("\n== Dynamic rotors: adiabaticity of stage II ==")
# energy densities of the rotor response at field q (polarisation energy ~ q^2/8piG)
for qa in [1.0, 0.1, 0.01, 0.002]:
    U = (qa * A0)**2 / (8 * np.pi * G)
    p(f"q = {qa:5} a0 : field energy density q^2/8piG = {U:.3g} J/m^3")
U_ref = (0.1 * A0)**2 / (8 * np.pi * G)
t_dyn = 1e8 * YR
w_dyn = 2 * np.pi / t_dyn
p(f"\n(a) gyroscopic spin-1/2 sites of pitch d: precession omega = 2 U d^3 / hbar")
for name, d in [("Planck pitch sqrt(pi) l_P", np.sqrt(np.pi) * LP), ("1e-15 m", 1e-15), ("1e-12 m", 1e-12),
                ("lambda_C(1e-2 eV)", lambda_C(1e-2))]:
    w = 2 * U_ref * d**3 / HBAR
    p(f"  d = {name:26s} = {d:.3g} m : omega = {w:.3g} s^-1, omega*t_dyn/2pi = {w/w_dyn:.3g}")
for qa in [1.0, 0.1, 0.01]:
    U = (qa * A0)**2 / (8 * np.pi * G)
    dmin = (HBAR * w_dyn / (2 * U))**(1 / 3)
    p(f"  adiabatic (omega > 2pi/1e8 yr) needs d > {dmin:.3g} m at q = {qa} a0  (= {dmin/LP:.3g} l_P)")
s_B = HBAR / (2 * (np.sqrt(np.pi) * LP)**3)
p(f"  Berry coefficient of spin-1/2 Planck sites s_B = hbar n/2 = {s_B:.3g} J s m^-3 (1227: 1.3e70)")

p(f"\n(b) inertial links (second order), L = (4piG J_b/2c^2)|dX/dt|^2 - (4piG kappa/2)|DX|^2 - U(X):")
p("    omega^2 = c^2 (U1'' + kappa k^2)/J_b ; front speed c sqrt(kappa/J_b) <= c iff J_b >= kappa")
for Jb in [1.0, 10.0, 1e4]:
    wg = C / np.sqrt(Jb * KAPPA)
    p(f"  J_b = {Jb:g} kappa : gap omega >= c/sqrt(J_b) = {wg:.3g} s^-1 ; period {2*np.pi/wg/YR:.3g} yr ; adiabatic: {wg/w_dyn:.3g}")
Jb_max = (C * t_dyn / (2 * np.pi))**2 / KAPPA
p(f"  quasi-static stage II valid as long as J_b << {Jb_max:.3g} kappa")

p("\n== Equivalence of the u inertia with the Berry term of 1227 (b parameter) ==")
I = KU / (np.pi**2 * C**2)
sB_star = np.sqrt(2 * I * PI0)
p(f"I = K_u/(pi^2 c^2) = {I:.3g} J s^2 m^-3 ; s_B* = sqrt(2 I Pi0) = {sB_star:.3g} J s m^-3 (1227: 0.056)")
n_star = 2 * sB_star / HBAR
p(f"spin-1/2 site density giving s_B*: n = {n_star:.3g} m^-3, pitch {n_star**(-1/3):.3g} m (1227: 1e33, 1e-11 m)")

open('v1_inventory_out.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
