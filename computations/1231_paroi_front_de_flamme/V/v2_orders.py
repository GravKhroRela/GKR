"""Q2 - orders of magnitude. Charge falling onto the Milky Way today; flame push vs v27 wall deficit.
(a) E's estimate sig*^2 rho_total (NFW c=10, M200c=1.2e12) and the same for the charge only;
(b) infall stream: Mdot from Fakhouri+2010 (mean, median; total growth, an UPPER value of today's physical inflow
    for 1e12 halos: pseudo-evolution, Gao et al. 2023 find galactic-halo inflow almost stopped at z ~ 0),
    speed from free fall from r_ta = 1 Mpc in the (extrapolated) NFW potential, bracket V_c .. sqrt2 V_c;
(c) push one way and two ways (in + out), thin wall, and integrated over thick walls;
(d) deficit F (v27, 1216 family incl. walls encroaching below r_ex); required Mdot; best ratio push/F over all walls.
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1231/V")
import numpy as np
from scipy.integrate import simpson
from lib1231 import (G, PI0, SIGS, FB, NFW, RHOCRIT0, Mdot_F10, push_flux, v_infall, dv_step, GYR, deficit_grid)
from lib1230 import step_fields

Rs = np.array([220., 300., 400., 550.])
print(f"PI0 = {PI0:.4e} Msun (km/s)^2/kpc^3 ; sig*^2 rho / PI0 = rho / {PI0/SIGS**2/RHOCRIT0:.2f} rho_crit")

print("\n=== (a) E's estimate: sig*^2 rho_NFW(r) / PI0 ===")
for lab, H in [("c=10, 1.2e12", NFW(1.2e12, c=10.0)), ("DM14 1.0e12", NFW(1.0e12)), ("DM14 1.2e12", NFW(1.2e12)), ("DM14 1.5e12", NFW(1.5e12))]:
    tot = SIGS**2 * H.rho(Rs) / PI0
    print(f"  {lab:13s} (c={H.c:5.2f}, R200={H.R200:5.1f}) total: " + "  ".join(f"{r:.0f}:{t:5.2f}" for r, t in zip(Rs, tot))
          + "   | charge only (x0.843): " + " ".join(f"{t*(1-FB):5.2f}" for t in tot))

print("\n=== (b) infall stream today ===")
rows = []
for M in (1.0e12, 1.2e12, 1.5e12):
    H = NFW(M)
    for kind in ("median", "mean"):
        Mc = (1 - FB) * Mdot_F10(M, kind)
        for r in Rs:
            vff = v_infall(H, r)
            Vc = np.sqrt(G * H.M(r) / r)
            rho_s = Mc / GYR / (4 * np.pi * r**2 * vff)
            pushes = [push_flux(Mc, r, v) / PI0 for v in (vff, Vc, np.sqrt(2) * Vc)]
            rows.append((M, kind, r, Mc, vff, Vc, rho_s, *pushes))
print("  M200    kind    r   Mdot_c(Msun/Gyr) v_ff  V_c  rho_stream/rho_crit  stream/NFW  | push one-way (PI0): v_ff, V_c, sqrt2 V_c")
for (M, kind, r, Mc, vff, Vc, rho_s, p1, p2, p3) in rows:
    H = NFW(M)
    print(f"  {M:.1e} {kind:6s} {r:4.0f}  {Mc:.2e}   {vff:5.0f} {Vc:5.0f}   {rho_s/RHOCRIT0:6.2f}   {rho_s/H.rho(r):6.3f}  | "
          f"{p1:.3f} {p2:.3f} {p3:.3f}")

pmax = {r: max(max(x[7:]) for x in rows if x[2] == r) for r in Rs}
pmin = {r: min(min(x[7:]) for x in rows if x[2] == r) for r in Rs}
print("  one-way push range (PI0): " + "  ".join(f"{r:.0f}: {pmin[r]:.3f}-{pmax[r]:.3f}" for r in Rs))
print("  two-way (in+out, x2):     " + "  ".join(f"{r:.0f}: {2*pmin[r]:.3f}-{2*pmax[r]:.3f}" for r in Rs))

print("\n=== (c) thick walls: P = sig*^2 int rho |lam'| dr with rho = Mdot/(4pi r^2 v), v^2 = v_ff^2 + 2 sig*^2 lam ===")
H = NFW(1.5e12); Mc = (1 - FB) * Mdot_F10(1.5e12, "mean")
for r0, w in [(287.5, 25), (250, 100), (100, 400), (180, 600), (250, 600)]:
    r = np.linspace(r0, r0 + w, 20001)
    lam, u, up, upp = step_fields(r, r0, w)
    lamp = (np.pi / 2) * np.sin(np.pi * u) * up
    v = np.sqrt(v_infall(H, r)**2 + 2 * SIGS**2 * lam)
    rho = Mc / GYR / (4 * np.pi * r**2 * v)
    P = simpson(SIGS**2 * rho * np.abs(lamp), x=r) / PI0
    Rh = r0 + w / 2
    print(f"  r0={r0:5.1f} w={w:4.0f} R_h={Rh:5.1f}: P = {P:.3f} PI0 ; thin formula at R_h = {push_flux(Mc, Rh, v_infall(H, Rh))/PI0:.3f}")

print("\n=== (d) deficit F (v27) on the 1216/1230 family, and the best possible flame ratio ===")
r0s = [60, 100, 140, 180, 220, 260, 300, 350, 400, 450]
ws = [25, 50, 100, 200, 300, 400, 600, 800]
grid = deficit_grid(r0s, ws)
best = []
for (r0, w, Rh, F, B, C, Jc) in grid:
    # most generous flame: Fakhouri mean 1.5e12, two ways, speed sqrt2 V_c, integrated over the wall
    r = np.linspace(r0, r0 + w, 4001)
    lam, u, up, upp = step_fields(r, r0, w)
    lamp = (np.pi / 2) * np.sin(np.pi * u) * up
    Vc = np.sqrt(G * H.M(r) / r)
    v = np.sqrt(2 * Vc**2 + 2 * SIGS**2 * lam)
    rho = 2 * Mc / GYR / (4 * np.pi * r**2 * v)     # two streams
    P = simpson(SIGS**2 * rho * np.abs(lamp), x=r) / PI0
    best.append((r0, w, Rh, F, P, P / F))
best = np.array(best)
print("   r0    w    R_h     F(PI0)   P_flame,max   P/F")
for b in best:
    if b[1] in (25, 100, 300, 600, 800):
        print(f"  {b[0]:4.0f} {b[1]:4.0f}  {b[2]:6.1f}  {b[3]:8.2f}   {b[4]:8.3f}   {b[5]:.3f}")
i = np.argmax(best[:, 5])
print(f"  maximum P/F over {len(best)} walls = {best[i,5]:.3f} (r0={best[i,0]:.0f}, w={best[i,1]:.0f}, R_h={best[i,2]:.0f}, F={best[i,3]:.2f})")

print("\n  minimum deficit near target radii (|R_h - R| <= 30 kpc) and Mdot_c required (one way, v = v_ff):")
for R in Rs:
    sel = np.abs(grid[:, 2] - R) <= 30
    if not sel.any():
        continue
    k = np.argmin(np.where(sel, grid[:, 3], np.inf))
    F = grid[k, 3]
    Hm = NFW(1.2e12)
    dv = dv_step(v_infall(Hm, R))
    Mreq = F * PI0 * 4 * np.pi * R**2 / dv * GYR
    print(f"  R={R:.0f}: min F = {F:6.2f} PI0 (r0={grid[k,0]:.0f}, w={grid[k,1]:.0f}) ; push available {pmin[R]:.3f}-{2*pmax[R]:.3f} ;"
          f" Mdot_c needed = {Mreq:.2e} Msun/Gyr = {Mreq/((1-FB)*Mdot_F10(1.2e12,'mean')):.0f} x Fakhouri mean")
print("  E's whole-density bound sig*^2 rho_tot vs min F: see (a); the one-way mass flux it implies at 220 kpc (v = 300 km/s):",
      f"{4*np.pi*220**2*NFW(1.2e12, c=10.).rho(220.)*300*GYR:.2e} Msun/Gyr")
np.save("/home/claude/gkr/dossier_1231/V/v2_grid.npy", grid)
