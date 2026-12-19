"""1230 / V - Q3: what track A must not break.
(a) background thresholds and big-bubble stability; (b) non-percolation along the web (density threshold now
scaled by (theta_bar/3H)^2), with and without the K_u gradient cost; (c) local density vs theta on LCDM infall shells;
(d) galaxy/group switch radii (1.9 / 0.24 R500) with the penalty removed in bound regions.
Penalty of A (clock no longer coupled): Pi_A = lam PI0(z) (theta_bar/3H)^2, linear in lam -> at zero field
birth = coexistence = return = PI0 (theta/3H)^2 / sig*^2 ; v27 (relaxed clock): PI0 : PI0/2 : PI0/4.
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1230/V')
import numpy as np
from scipy.optimize import brentq
from lib1230 import *

def birth_v27(z):        # 1 + delta_th of v27 (alpha = 3e-6), mean charge density units
    return Ez(z)**2 / (0.0399 * (1 + z)**3)

print("(a) Background (theta = 3H on the comoving background):")
for z in [0, 1, 1.5, 3, 10]:
    b = birth_v27(z)
    print(f"   z={z:4.1f}: v27 birth/coex/return = {b:6.2f} / {b/2:6.2f} / {b/4:6.2f} ;  A: {b:6.2f} / {b:6.2f} / {b:6.2f}  (no zero-field hysteresis)")
print(f"   big-bubble stability (net cost / latent heat, min over z): v27 = {min(birth_v27(z)/2 for z in np.linspace(0,30,3001)):.2f},"
      f"  A = {min(birth_v27(z) for z in np.linspace(0,30,3001)):.2f}  -> alpha bound 7.6e-7 -> {7.6e-7/2:.1e}")

print("\n(b) Non-percolation (Einasto+18 percolation threshold 5-8 mean density, measured to z ~ 1):")
cases = [("background-like (theta=3H)", 1.0), ("sheet after 1-axis collapse (theta~2H)", 2 / 3),
         ("filament after 2-axis collapse (theta~H)", 1 / 3), ("turnaround shell / node (theta~0)", 0.0)]
for z in [0.0, 1.0, 1.5]:
    b = birth_v27(z)
    print(f"   z = {z}: v27 coexistence threshold = {b/2:.2f}  -> alpha_min(5..8) = {3e-6*5/(b/2):.2e}..{3e-6*8/(b/2):.2e}")
    for name, x in cases:
        thA = b * x**2
        if thA > 0:
            print(f"      A, {name:42s}: threshold = {thA:6.2f}  -> alpha_min(5..8) = {3e-6*5/thA:.2e}..{3e-6*8/thA:.2e}")
        else:
            print(f"      A, {name:42s}: threshold = field cost only -> no alpha works")
print("   pulsar bound: alpha < 5e-6 (Liu+20), 6e-6 (Gupta+21)")

print("\n   With the K_u gradient cost (slab of thickness d, Dirichlet walls): polarisation grows if sig*^2 rho - Pi > 2 K_u / d^2.")
LK = np.sqrt(KU / PI0)
print(f"   sqrt(K_u/PI0) = {LK:.0f} kpc ; filament diameters ~ 2-5 h^-1 Mpc = {2/h:.1f}-{5/h:.1f} Mpc (Cautun+14)")
for z in [0.0, 1.0]:
    Pz = Ez(z)**2              # PI0(z)/PI0(0)
    rb = 0.262 * (1 + z)**3 * OM / OM   # mean charge density in units of rho_bar_c(0) ... per (1+z)^3
    for dens in [3, 5, 8]:
        gain = dens * (1 + z)**3 * RHOBAR_C * SIGS**2 / PI0          # sig*^2 rho in PI0(0) units
        for name, x in [("v27 birth", 1.0), ("A filament", 1 / 3), ("A sheet", 2 / 3)]:
            cost = Pz * x**2
            net = gain - cost
            d = np.sqrt(2 * KU / (net * PI0)) / 1e3 if net > 0 else np.inf
            print(f"   z={z:3.1f} rho={dens} rho_bar: {name:11s}  sig*^2 rho = {gain:6.3f}, Pi = {cost:6.3f} PI0(0)  -> d_min = {d:6.2f} Mpc")

print("\n(c) LCDM spherical infall: local density and theta along the shells (local density = (1/3r^2) d(r^3 Delta)/dr):")
dta = brentq(lambda d: shell_today(d)[1], 0.8, 1.5, xtol=1e-7)
Dta = shell_today(dta)[0]
ds = np.linspace(0.05, 1.62, 160)
out = np.array([shell_today(d) for d in ds])
for eps in [0.5, 1.0]:
    x = (ds / dta)**(-1 / eps)
    r = (x * Dta / out[:, 0])**(1 / 3)
    o = np.argsort(r); r, Dl, fl = r[o], out[o, 0], out[o, 1]
    loc = np.gradient(r**3 * Dl, r) / (3 * r**2)
    th = np.gradient(r**3 * fl, r) / r**2 / 3
    for target in [3, 5, 8, 15]:
        i = np.argmin(np.abs(loc - target))
        print(f"   eps={eps}: local density {loc[i]:5.2f} rho_m at r/R_ta = {r[i]:.2f}: theta/3H = {th[i]:+.3f}, (theta/3H)^2 = {th[i]**2:.3f}")

print("\n(d) Galaxy/group switch in inherited NFW halos (coexistence: sig*^2 rho_c > Pi + U1(q)/4piG):")
def outer(H, pen):
    r = np.logspace(np.log10(H.rs * 0.02), np.log10(H.R200 * 6), 4000)
    qc = np.minimum(G * (1 - FB) * H.M(r) / r**2, A0)
    gain = SIGS**2 * (1 - FB) * H.rho(r)
    cost = pen + U1(qc) / FOURPIG
    ok = (gain > cost) & (qc < A0)
    return r[ok].max() if ok.any() else 0.0
for M500 in [5e12, 1.2e13, 2.5e13]:
    H = nfw_from_M500(M500); R5 = H.R_delta(500)
    print(f"   M500 = {M500:.1e}: r_coex/R500  v27 (Pi0/2) = {outer(H, PI0/2)/R5:.2f} ;  A, bound region (Pi=0) = {outer(H, 0.0)/R5:.2f}"
          f" ;  A unrelaxed (Pi0) = {outer(H, PI0)/R5:.2f}   [R500 = {R5:.0f} kpc, R200 = {H.R200:.0f} kpc]")
def M_at(target, pen):
    f = lambda lm: outer(nfw_from_M500(10**lm), pen) / nfw_from_M500(10**lm).R_delta(500) - target
    return 10**brentq(f, 11.5, 14.5, xtol=1e-4)
print(f"   M500 where r_coex = 0.24 R500: v27 = {M_at(0.24, PI0/2):.2e} ; A (Pi=0) = {M_at(0.24, 0.0):.2e}")
print(f"   M500 where r_coex = 1.9 R500:  v27 = {M_at(1.9, PI0/2):.2e} ; A (Pi=0) = {M_at(1.9, 0.0):.2e}")
print(f"\n(e) V_inf = sqrt(2 G K_u / pi sig*^2) = {V_inf():.2f} km/s : contains no penalty -> unchanged by A.")
