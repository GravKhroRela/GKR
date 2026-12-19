"""Q3 - stability of a flame-held wall. The wall (field configuration of u) has inertia sigma_w/c^2, negligible:
its velocity Rdot is fixed at each instant by the balance   rho0(R) F(v0(R) + Rdot) = F_def(R)
(F(v) = v (sqrt(v^2+2s^2) - v) increasing: a wall moving towards the inflow gets MORE push).
Equilibrium R*: rho0 F(v0) = F_def. Linearising: dRdot/dR = d/dR[F^-1(F_def/rho0) - v0]  ->  stable iff < 0.
We build a hypothetical equilibrium by boosting Mdot (k x Fakhouri mean) so that it exists at R* = 300, 400, 550 kpc,
then integrate dR/dt for perturbed starts.  Envelope F_def(R_h) = min over the 1216 family with r0 >= r_ex.
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1231/V")
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from lib1231 import PI0, SIGS, FB, NFW, Mdot_F10, v_infall, Fv, GYR, deficit_grid

grid = deficit_grid([180, 200, 220, 260, 300, 350, 400, 450, 500], [25, 50, 100, 200, 300, 400, 600, 800])
Rh_bins = np.arange(200, 801, 25.0)
env = []
for R in Rh_bins:
    sel = np.abs(grid[:, 2] - R) <= 20
    env.append(grid[sel, 3].min() if sel.any() else np.nan)
env = np.array(env); ok = np.isfinite(env)
Rb, Fb = Rh_bins[ok], env[ok]
# smooth power-law envelope
p = np.polyfit(np.log(Rb), np.log(Fb), 2)
Fdef = lambda R: PI0 * np.exp(np.polyval(p, np.log(R)))
print("envelope min F_def(R_h) (PI0), walls with r0 >= r_ex = 180 kpc:")
print("  " + "  ".join(f"{R:.0f}:{F:.2f}" for R, F in zip(Rb, Fb)))
dlnF = np.polyval(np.polyder(p), np.log(Rb))
print("  d ln F_def / d ln R: " + " ".join(f"{x:.2f}" for x in dlnF[::3]))

H = NFW(1.2e12)
Mc0 = (1 - FB) * Mdot_F10(1.2e12, "mean")
def rho0(R, k): return k * Mc0 / GYR / (4 * np.pi * R**2 * v_infall(H, R))
def Finv(y):
    if y >= SIGS**2 * (1 - 1e-12): return np.inf
    return brentq(lambda v: Fv(v) - y, 0.0, 1e7)
def Rdot(R, k):
    y = Fdef(R) / rho0(R, k)
    vrel = Finv(y)
    return min(vrel - v_infall(H, R), 3e5)

print("\nlog-slope of the required wall-frame speed: d ln(F_def/rho0)/d ln R (must be < 0 near R* for stability, with v0 decreasing outward):")
for R in (250, 300, 400, 550, 700):
    e = 1e-3
    g = lambda RR: np.log(Fdef(RR) / rho0(RR, 1.0))
    print(f"  R={R}: d ln(F_def/rho0)/d ln R = {(g(R*(1+e))-g(R*(1-e)))/(2*e):+.2f} ;  d ln v0/d ln R = "
          f"{(np.log(v_infall(H,R*(1+e)))-np.log(v_infall(H,R*(1-e))))/(2*e):+.2f}")

for Rstar in (300.0, 400.0, 550.0):
    # boost k so that rho0 F(v0) = F_def at R*
    k = Fdef(Rstar) / (Fv(v_infall(H, Rstar)) * rho0(Rstar, 1.0))
    if Fdef(Rstar) / rho0(Rstar, k) >= SIGS**2:
        print(f"R*={Rstar}: impossible"); continue
    e = 1e-3
    slope = (Rdot(Rstar * (1 + e), k) - Rdot(Rstar * (1 - e), k)) / (2 * e * Rstar)
    print(f"\nhypothetical equilibrium at R* = {Rstar:.0f} kpc needs Mdot_c = {k*Mc0:.2e} Msun/Gyr (k = {k:.0f} x Fakhouri mean);"
          f" dRdot/dR = {slope:+.3f} (km/s)/kpc -> {'UNSTABLE' if slope > 0 else 'stable'}, e-folding time {1/abs(slope)/GYR*1e3:.0f} Myr")
    for dR in (-5.0, +5.0):
        ev_lo = lambda t, y: y[0] - 0.5 * Rstar; ev_lo.terminal = True
        ev_hi = lambda t, y: y[0] - 2.0 * Rstar; ev_hi.terminal = True
        sol = solve_ivp(lambda t, y: [Rdot(y[0], k)], [0, 10 * GYR], [Rstar + dR], events=[ev_lo, ev_hi], max_step=0.01 * GYR, rtol=1e-8)
        print(f"   start R*{dR:+.0f} kpc: after {sol.t[-1]/GYR:.2f} Gyr R = {sol.y[0,-1]:.0f} kpc")
print("\nNote: if F_def/rho0 > sig*^2 (always true with the real Mdot), no outward wall speed balances the tension:"
      " the wall recedes (snowplow regime of the v27, 74-370 km/s).")
for R in (220, 300, 400, 550):
    print(f"  R={R}: F_def/(rho0 sig*^2) with Fakhouri mean = {Fdef(R)/(rho0(R,1.0)*SIGS**2):.1f}")

print("\n=== stability criterion for wall families (y = F_def/rho0; stable needs (dF^-1/dy) dy/dR < dv0/dR) ===")
from lib1231 import wall_balance
def F_of(Rh, w):
    return wall_balance(Rh - w / 2, w, lambda r: 0.0 * r)['F'] / PI0 + 0.5
for lab, wfun in [("fixed w=100", lambda R: 100.0), ("fixed w=300", lambda R: 300.0),
                  ("w=0.36 R (natural K_u layer 4.4 V_inf/V r, V=200)", lambda R: 0.36 * R),
                  ("w=0.8 R", lambda R: 0.8 * R)]:
    out = []
    for Rstar in (300.0, 400.0, 550.0):
        if Rstar - wfun(Rstar) / 2 < 180: out.append(f"{Rstar:.0f}: r0<r_ex"); continue
        F0 = F_of(Rstar, wfun(Rstar))
        k = F0 * PI0 / (Fv(v_infall(H, Rstar)) * rho0(Rstar, 1.0))
        e = 0.02
        def Rd(R):
            y = F_of(R, wfun(R)) * PI0 / rho0(R, k)
            return Finv(y) - v_infall(H, R)
        s = (Rd(Rstar * (1 + e)) - Rd(Rstar * (1 - e))) / (2 * e * Rstar)
        out.append(f"{Rstar:.0f}: F={F0:.2f}, k={k:.0f}, dRdot/dR={s:+.3f} {'UNSTABLE' if s > 0 else 'stable'} (tau={1/abs(s)/GYR:.2f} Gyr)")
    print(f"  {lab}: " + " | ".join(out))
