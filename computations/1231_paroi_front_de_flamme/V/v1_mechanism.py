"""Q1 - mechanism. Planar stationary dust flux through a static latent-heat step; moving wall; two-way crossing.
Checks: (A) push = sig*^2 int rho|lam'| = jump of momentum flux = rho0 F(v0) <= sig*^2 rho0;
(B) energy: static wall -> charge gains sig*^2 per unit mass; wall moving outward at w -> charge gains sig*^2 - w dv'
    (the rest is work done on the wall), checked by integrating test particles in the lab frame;
(C) exit crossing: inward impulse again, energy -sig*^2: in+out pushes twice with zero net heating;
(D) heating power / push = (v_in + v0)/2 >= sig*/sqrt2.
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1231/V")
import numpy as np
from scipy.integrate import solve_ivp, simpson
from lib1231 import SIGS, Fv, dv_step

s = SIGS
print("=== A. stationary planar flux through lam(x) = (1 - tanh(x/w))/2  (inside x<0, lam=1) ===")
x = np.linspace(-400, 400, 400001)
for w in (2.0, 20.0, 100.0):
    lam = 0.5 * (1 - np.tanh(x / w))
    lamp = -0.5 / w / np.cosh(x / w)**2
    for v0 in (0.0 + 1e-6, 50., 150., 300., 1000.):
        rho0 = 1.0
        v = np.sqrt(v0**2 + 2 * s**2 * lam)          # inward speed
        rho = rho0 * v0 / v
        P = simpson(s**2 * rho * np.abs(lamp), x=x)
        dmom = rho[0] * v[0]**2 - rho[-1] * v[-1]**2
        print(f"  w={w:5.1f} v0={v0:7.1f}: sig^2 int rho|lam'| = {P:12.2f}  d(rho v^2) = {dmom:12.2f}  rho0 F(v0) = {Fv(v0):12.2f}"
              f"  F/sig^2 = {Fv(v0)/s**2:.3f}")
print("  F(v)/sig*^2 -> 1 for v >> sig*: the push is at most sig*^2 rho0 (E's estimate is this bound with rho0 = all the local density)")

print("\n=== B. energy bookkeeping, test particles in the LAB frame, wall moving at velocity +w (outward, towards the inflow) ===")
wth = 5.0
def lam_of(xx): return 0.5 * (1 - np.tanh(xx / wth))
def dlam(xx): return -0.5 / wth / np.cosh(xx / wth)**2
for w in (0.0, 20.0, 100.0, 250.0):
    for v0 in (50.0, 150.0):
        def rhs(t, y):
            X, U = y                                   # U = dX/dt (lab); force = +s^2 dlam/dx evaluated at X - w t
            return [U, s**2 * dlam(X - w * t)]
        sol = solve_ivp(rhs, [0, 6.0], [200.0, -v0], rtol=1e-11, atol=1e-9, max_step=0.002)
        vin_lab = sol.y[1, -1]
        dKE = 0.5 * vin_lab**2 - 0.5 * v0**2
        vrel = v0 + w
        pred = s**2 - w * dv_step(vrel)
        print(f"  w={w:6.1f} v0={v0:6.1f}: lab KE gain = {dKE:9.1f} (km/s)^2 ; sig^2 - w*dv' = {pred:9.1f} ; fraction to wall = {w*dv_step(vrel)/s**2:.3f}")
print("  -> a static wall (w=0) gives the WHOLE step sig*^2 to the charge; only an advancing wall takes w*dv'/sig*^2 of it")

print("\n=== C. exit crossing: particle from inside (lam=1) moving outward ===")
for vout in (400.0, 360.0):
    sol = solve_ivp(lambda t, y: [y[1], s**2 * dlam(y[0])], [0, 5.0], [-200.0, vout], rtol=1e-11, atol=1e-9, max_step=0.002)
    vend = sol.y[1, -1]
    print(f"  v_in = {vout:.0f} -> v_out = {vend:.1f} km/s (expected sqrt(v^2-2s^2) = {np.sqrt(max(vout**2-2*s**2,0)):.1f});"
          f" impulse received = {vend - vout:.1f} km/s (inward): the wall is pushed OUT again")
print("  in + out: push 2 j dv, net energy change of the charge 0 (it leaves with the step energy)")

print("\n=== D. heating power per unit push (static wall): H/P = sig*^2/dv = (v_in + v0)/2 ===")
for v0 in (0.0, 100.0, 150.0, 250.0, 500.0):
    vin = np.sqrt(v0**2 + 2 * s**2)
    print(f"  v0={v0:6.1f}: v_in={vin:6.1f}, H/P = {s**2/dv_step(v0):6.1f} km/s (min sig*/sqrt2 = {s/np.sqrt(2):.1f})")

print("\n=== E. where the momentum goes (planar slab fed from both sides, steady) ===")
print("  inside, the two streams (rho_in, v_in) meet; a steady interior must stop them: interior pressure P_int = j v_in.")
for v0 in (100.0, 150.0, 200.0):
    vin = np.sqrt(v0**2 + 2 * s**2)
    # stagnated gas: rho_st sigma^2 = j v_in, and energy: (3/2) sigma^2 = v_in^2/2 (all kinetic energy thermalised)
    sig_st = vin / np.sqrt(3)
    print(f"  v0={v0:5.0f}: push/j = {dv_step(v0):6.1f}, interior P/j = {vin:6.1f}, stagnated 1D dispersion = {sig_st:6.1f} km/s"
          f"  (a domain of V_c = 200 km/s tolerates sigma_p < {0.12*200:.0f})")
