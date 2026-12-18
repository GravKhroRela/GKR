"""1220 / V - Q1(b): proper speed of a polarisation front (state field, L_u = -K_u/2 (d u)^2, c_u = c, no friction).

(i)  analytic: linear growth in an unstable region (E'(0) = A < 0): (1/c^2) u_tt - lap u = -(pi^2 A / 2 K_u) u.
(ii) numerical: 1D planar Klein-Gordon front, units ell0 = sqrt(K_u/PI0), t in ell0/c, energy density in PI0:
       u_tt = u_xx - dW/du,  W(u) = lam/(1+lam) + (k - S) lam - b lam^2,   lam = sin^2(pi u / 2)
     (selection energy at fixed charge: Pi/PI0 + cost k - gain S, concave part b = q^2/8piG/PI0).
     Cases: unstable (W'(0) < 0), metastable (W'(0) > 0 > W(1)), and W(1) > 0 (front recedes).
(iii) thin wall pushed through dust of density rho_d: (sigma_w/c^2) d(gamma v)/dt = rho_d F(v) - P_in,
     F(v) = v (sqrt(v^2 + 2 sig*^2) - v)  (1215 / article): fixed point v* is repulsive.
(iv) MW gap: wall left at the coexistence radius with the labelled charge at r_ex: closing time.
"""
import numpy as np
from lib1220 import *

print("=== (i) unstable region: growth rate and length ===")
for A in [0.25, 1.0, 4.0, 20.0]:
    ellA = np.sqrt(2 * KU / (np.pi**2 * A * PI0))
    print(f"  |A| = {A:5.2f} PI0: ell_A = {ellA:6.1f} kpc, e-folding time ell_A/c = {ellA / C_KMS * GYR * 1e3:6.3f} Myr;"
          f" linear spreading (pulled-front) speed of the KG tachyonic band = c")
print("  (saddle point: omega^2 = c^2 k^2 - c^2/ell_A^2, k = i kappa: v = Im w / Im k = c sqrt(1 + 1/(kappa ell_A)^2) -> min = c)")


def run_front(S, k=0.0, b=0.0, L=600.0, dx=0.05, T=250.0, seed_width=8.0):
    x = np.arange(0, L, dx)
    n = len(x)
    u = np.where(x < seed_width, 1.0, 0.0) * 1.0
    # compact seed (u = 0 exactly beyond 2*seed_width): no precursor tail, so the level set cannot outrun the signal
    tt = np.clip((x - seed_width) / seed_width, 0, 1)
    u = 1 - tt**3 * (10 - 15 * tt + 6 * tt**2)
    dt = 0.98 * dx                      # numerical domain of dependence dx/dt ~ c (no artificial precursor)
    def dW(u):
        lam = np.sin(np.pi * u / 2)**2
        dlam = (np.pi / 2) * np.sin(np.pi * u)
        return dlam * (1 / (1 + lam)**2 + (k - S) - 2 * b * lam)
    u_prev = u.copy()
    out = []
    steps = int(T / dt)
    for it in range(steps):
        lap = np.empty_like(u)
        lap[1:-1] = (u[2:] - 2 * u[1:-1] + u[:-2]) / dx**2
        lap[0] = 2 * (u[1] - u[0]) / dx**2
        lap[-1] = 2 * (u[-2] - u[-1]) / dx**2
        u_new = 2 * u - u_prev + dt**2 * (lap - dW(u))
        u_new[0] = u_new[1]
        u_prev, u = u, np.clip(u_new, -0.5, 1.5)
        if it % int(5.0 / dt) == 0:
            # front: last point where u > 0.5
            idx = np.where(u > 0.5)[0]
            out.append(((it + 1) * dt, x[idx[-1]] if len(idx) else 0.0))
    return np.array(out)


print("\n=== (ii) 1D planar front, dimensionless (speed in units of c) ===")
cases = [("unstable   W'(0) = 1 - S = -1.0", dict(S=2.0)),
         ("unstable   W'(0) = -0.2        ", dict(S=1.2)),
         ("metastable W'(0)=+0.25, W(1)=-0.25", dict(S=0.75)),
         ("metastable W'(0)=+0.45, W(1)=-0.05", dict(S=0.55)),
         ("W(1) = +0.25 (polarised costlier) ", dict(S=0.25))]
for name, kw in cases:
    tr = run_front(**kw)
    t, xf = tr[:, 0], tr[:, 1]
    v = np.gradient(xf, t)
    sel = [10, 25, 50, 100, 200, 245]
    s = ", ".join(f"t={tt:.0f}: x={np.interp(tt, t, xf):6.1f}, v={np.interp(tt, t, v):5.3f}" for tt in sel)
    print(f"  {name}: {s}")

print("\n=== (iii) thin wall through dust: repulsive fixed point ===")
for x in [0.25, 0.5, 1.0, 2.0, 3.0, 10.0]:
    print(f"  v = {x:5.2f} sig* = {x*SIGS:6.0f} km/s : F(v)/sig*^2 = {Fv(x*SIGS)/SIGS**2:.3f}")
print("  rho_d F(v) rises monotonically from 0 to sig*^2 rho_d: if sig*^2 rho_d < P_in no advance at any speed;"
      " otherwise v* with rho_d F(v*) = P_in is unstable (v < v*: decelerates and recedes; v > v*: runs away towards c).")

print("\n=== (iv) MW gap closing (wall at coexistence radius, labelled charge at the law up to r_ex) ===")
g = SAMPLE[2]
for Rw in [440.0, 510.0, 550.0]:
    for w in [100.0, 300.0, 600.0]:
        sig_w = KU * 1.4286 / w                     # surface energy of the quintic step, Msun (km/s)^2/kpc^2
        # relativistic thin-wall integration from rest
        R, p, t = Rw, 0.0, 0.0                     # p = gamma v (km/s)
        dt = 1e-6                                   # kpc/(km/s)
        while R > g.rex and t < 1.0:
            F, B, C, Jc = F_wall(g, R, g.Mc, w)
            Pin = F - (0.0)                          # inward; gap: lam = 1 down to r_ex, no shell (Jc = 0) - use wall-edge form
            p -= Pin * C_KMS**2 / sig_w * dt
            v = p / np.sqrt(1 + (p / C_KMS)**2)
            R += v * dt; t += dt
        print(f"  R_w = {Rw:4.0f} kpc, w = {w:4.0f} kpc: reaches r_ex after {t*GYR*1e3:6.2f} Myr, gamma = {np.sqrt(1+(p/C_KMS)**2):6.1f}")
