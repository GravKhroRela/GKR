"""1221 / V - Q1: damped wall.
(A) 1D check of the steady-wall formula with the full (relativistic, damped) state-field equation, dimensionless
    (lengths l0, times l0/c, energies PI0, K_u = 1):  u_tt + Gam u_t = u_xx - e'(u),  e = a lam - b lam^2.
    Prediction: v = P / (Gam * int u'^2 dx) exactly for a steady wall (P = -e(1) = b - a);
    small-v limit v/c = P/(Gam I0), I0 = static-kink integral of the tilt-removed well.
(B) Damping required so that the Milky-Way wall (1216 family, F from lib1220.F_wall) recoils by < 0.1 r_ex in 10 Gyr.
(C) The alternative 'bond inertia' (rotor-link inertia, propagation speed v* <= c, no dissipation).
"""
import numpy as np
from lib1221 import *

print("=== (A) 1D damped relativistic wall: measured speed vs formula ===")
a, b = 0.5, 1.0                       # u = 0 metastable (A = a > 0), E(1) = a - b = -0.5 : drive P = 0.5
P = b - a
def de(u):
    lam = np.sin(np.pi * u / 2)**2
    dl = (np.pi / 2) * np.sin(np.pi * u)
    return (a - 2 * b * lam) * dl
us = (np.arange(2000) + 0.5) / 2000
lam_s = np.sin(np.pi * us / 2)**2
es = (a * lam_s - b * lam_s**2) - lam_s * (a - b)
I0 = np.sum(np.sqrt(2 * np.clip(es, 0, None))) / 2000
print(f"  static-kink integral I0 = {I0:.4f} (l0^-1)")
for Gam in [0.3, 1.0, 3.0, 10.0, 30.0]:
    v_pred = P / (Gam * I0)
    v_rel = v_pred / np.sqrt(1 + v_pred**2)        # guess for relativistic saturation
    L = 120.0 if Gam >= 3 else 400.0
    dx = 0.04; x = np.arange(-L / 2, L / 2, dx); dt = 0.5 * dx
    u = 0.5 * (1 - np.tanh((x + L / 2 - 10) / 2.0)); u0 = u.copy()      # domain (u=1) on the left
    T = min(0.7 * (L - 30) / max(min(v_rel, 1.0), 1e-3), 6000.0)
    nstep = int(T / dt); pos = []; ts = []
    for n in range(nstep):
        lap = np.empty_like(u); lap[1:-1] = (u[2:] - 2 * u[1:-1] + u[:-2]) / dx**2
        lap[0] = lap[1]; lap[-1] = lap[-2]
        un = (2 * u - (1 - Gam * dt / 2) * u0 + dt**2 * (lap - de(u))) / (1 + Gam * dt / 2)
        u0, u = u, un
        if n % 200 == 0:
            i = np.argmin(np.abs(u - 0.5)); pos.append(x[i]); ts.append(n * dt)
    pos, ts = np.array(pos), np.array(ts)
    k = len(ts) // 2
    v_meas = np.polyfit(ts[k:], pos[k:], 1)[0]
    ux = np.gradient(u, dx); Iu = np.sum(ux**2) * dx
    ut = (u - u0) / dt
    # exact identity for the instantaneous state: P = Gam * int(-u_t u_x)... check steady: -u_t = v u_x
    v_id = P / (Gam * Iu)
    print(f"  Gam = {Gam:5.1f} (c/l0): v_meas = {v_meas:.4f} c | identity P/(Gam int u'^2) = {v_id:.4f} | "
          f"small-v P/(Gam I0) = {v_pred:.4f} | v_pred/sqrt(1+v_pred^2) = {v_rel:.4f}")

print("\n=== (B) damping required: recoil < 0.1 r_ex in 10 Gyr (MW, 1216 family, F at r_ex, lower bound) ===")
g = SAMPLE[2]
vmax = 0.1 * g.rex / 10.0                                   # kpc/Gyr
print(f"  l0 = {L0:.1f} kpc, l0/c = {T_L0*1e3:.3f} Myr; v_max = {vmax:.2f} kpc/Gyr = {vmax/KPC_PER_GYR_PER_KMS:.2f} km/s")
print("   r0    w |  R_h   F(PI0) | int u'^2 (1/kpc) | tau_u req (Gyr) | Gam_u req (1/Myr) | Gam_u*l0/c | wall speed if tau_u=10 Gyr (km/s)")
rows = []
for r0 in [180.0, 250.0]:
    for w in [25.0, 50.0, 100.0, 200.0, 300.0, 600.0]:
        F = F_wall(g, r0, g.Mc, w)[0]
        I1, I2, Rh = mobility_integrals(r0, w)
        tau_req = (F / PI0) / (I2 * vmax)            # v = F/(eta I2) with eta = tau PI0
        Gam = tau_req / T_L0**2                       # 1/Gyr
        v10 = (F / PI0) / (I2 * 10.0) / KPC_PER_GYR_PER_KMS
        rows.append((r0, w, F / PI0, tau_req))
        print(f"  {r0:4.0f} {w:4.0f} | {Rh:5.0f} {F/PI0:7.2f} |   {I2:.3e}      |  {tau_req:9.0f}      |  {Gam/1e3:9.2e}        | {Gam*T_L0:8.2e}  |  {v10:7.1f}")
tr = np.array([r[3] for r in rows])
print(f"  -> tau_u required: {tr.min():.0f} - {tr.max():.0f} Gyr  (Gam_u l0/c = {tr.min()/T_L0:.1e} - {tr.max()/T_L0:.1e}: deep overdamped)")
print("  same in terms of the LOCAL relaxation time inside the domain, tau_loc = eta_u / e''(u=1) with e''(1) = (pi^2/2)|E'(1)|:")
for r in [20.0, 50.0, 100.0]:
    rho = g.rho_law(r); q = G * g.Mlaw(r) / r**2
    Ep1 = abs(V(q) / FOURPIG - SIGS**2 * rho + PI0 / 4)
    print(f"    r = {r:4.0f} kpc: |E'(1)| = {Ep1/PI0:7.1f} PI0 -> tau_loc = tau_u * {1/(np.pi**2/2*Ep1/PI0):.2e}"
          f"  => tau_u = {tr.min():.0f}-{tr.max():.0f} Gyr gives tau_loc = {tr.min()/(np.pi**2/2*Ep1/PI0):.2f}-{tr.max()/(np.pi**2/2*Ep1/PI0):.2f} Gyr")

print("\n  article value tau = 3-10 Gyr read as tau_u: recoil distance in 10 Gyr = 0.1 r_ex * tau_req/tau")
for tau in [3.0, 10.0]:
    print(f"    tau_u = {tau:4.1f} Gyr: recoil in 10 Gyr = {0.1*g.rex*tr.min()/tau:.0f} - {0.1*g.rex*tr.max()/tau:.0f} kpc "
          f"(r_ex = {g.rex:.0f})")

print("\n=== (C) bond inertia instead of friction (Hamiltonian, wall 'light speed' v*) ===")
# wall mass per area m_w = gamma / v*^2 with gamma = K_u int u'^2 (spherical weighting); constant F: d = F t^2/(2 m_w)
for r0, w in [(180.0, 25.0), (180.0, 100.0), (180.0, 600.0), (250.0, 600.0)]:
    F = F_wall(g, r0, g.Mc, w)[0]
    I1, I2, Rh = mobility_integrals(r0, w)
    gam = KU * I2
    t = 10.0 / GYR                     # in kpc/(km/s)
    vstar = np.sqrt(2 * 0.1 * g.rex * gam / F) / t
    print(f"  r0={r0:4.0f} w={w:4.0f}: gamma/F = {gam/F:7.1f} kpc -> v* <= {vstar:6.2f} km/s; then a front grows by <= v* t = "
          f"{vstar*KPC_PER_GYR_PER_KMS*12:5.0f} kpc in 12 Gyr")
