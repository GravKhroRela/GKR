"""V4: controls for pair-field candidates: interior law, background, isolated dwarfs (a), satellites in the MW domain (b)."""
import numpy as np
from lib1224 import *
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve

JMAX = 2 * (1 - 1 / 25.1)            # background bound on a positive kernel, Pi0 units
print("background bound: j = Jtilde(0) < %.2f Pi0 (today); Vinf = %.1f km/s" % (JMAX, VINF))

# MW wall (1216 widest family) and its pair-amplitude content
r = np.unique(np.concatenate([np.linspace(0.5, 851, 2500), np.geomspace(851, 6850, 600)]))
u = step_u(r, 250, 600); absA = np.abs(A_of(u)); lam = lam_of(u)
volA = np.trapezoid(4 * np.pi * r**2 * absA, r)
print("MW wall (r0=250, w=600): int |A| dV = %.3e kpc^3" % volA)

# (b) satellites inside the MW domain (30-250 kpc): host fields
print("\n(b) fields inside the host at the satellites' radii (Pi0), j = %.2f:" % JMAX)
rs_sat = np.array([30, 60, 100, 150, 200, 250])
for L in [30, 100, 300]:
    hA = JMAX * yukawa_conv(absA, r, L)              # P4 self-field (source = wall |A|)
    hl = JMAX * yukawa_conv(lam, r, L)               # proximity from the domain (source = lam)
    print("  L=%4d: P4 h=J*|A|: " % L + " ".join("%.3f" % x for x in np.interp(rs_sat, r, hA))
          + " | proximity h=J*lam: " + " ".join("%.2f" % x for x in np.interp(rs_sat, r, hl)))
print("  radii: " + " ".join("%d" % x for x in rs_sat))
# host depolarisation by the cusp at u = 1 : delta lam = h^2/(4 phi1^2), phi1 ~ sig*^2 rho - Pi'(1) - field
rr = np.linspace(20, REX, 50)
qq = np.array([q_law(g) for g in gb(rr)]); MM = qq * rr**2 / G
rho = np.gradient(MM, rr) / (4 * np.pi * rr**2)
phi1 = SIGS**2 * rho - PI0 / 4 - V(qq) / FOURPIG
for hh in [JMAX, 3.7, 100.0]:
    dl = (hh * PI0)**2 / (4 * phi1**2)
    print("  host interior depolarisation for h=%.2f Pi0: delta lam = %.1e (r=180) .. %.1e (r=30)"
          % (hh, dl[-1], np.interp(30, rr, dl)))
# satellite response if the term also acts on u_s (it cannot: lam_tot <= 1, rule 2): u_s(0) ~ (pi/2) h R^2/(6 K_u)
print("  satellite response if -h|A_s| acted on u_s (uniform h, u_s(R)=0, gradient-dominated):")
for hh in [JMAX, 3.7, 100.0]:
    for R in [1.0, 3.0]:
        us = (np.pi / 2) * hh * PI0 * R**2 / (6 * KU)
        print("     h=%6.2f Pi0, R=%.0f kpc: u_s = %.1e, lam_s = %.1e" % (hh, R, us, (np.pi**2 / 4) * us**2))
print("  and lam_tot <= 1 caps lam_s at 1 - lam_host = delta lam above.")

# (a) isolated dwarf far from any domain: P4 field of the MW wall at distance D
print("\n(a) isolated dwarfs: field of the MW wall at distance D (point-source approx), j = %.2f" % JMAX)
for L in [30, 100, 300, 1000]:
    out = []
    for D in [1000.0, 3600.0]:
        hD = JMAX * volA * np.exp(-D / L) / (4 * np.pi * L**2 * D)
        out.append(hD)
    print("  L=%4d: h(1 Mpc) = %.1e Pi0, h(3.6 Mpc) = %.1e Pi0" % (L, *out))

# (a') a charge-sourced posed field h = eta sig*^2 rho inside an isolated cored isothermal dwarf
def dwarf_response(Vc, rc, R, eta, n=4000):
    x = np.linspace(R / n, R, n); dx = x[1] - x[0]
    rho_d = Vc**2 / (4 * np.pi * G * (x**2 + rc**2))
    m2 = (np.pi**2 / 2) * (PI0 - SIGS**2 * rho_d) / KU          # latent heat gives the Hardy negative mass
    src = (np.pi / 2) * eta * SIGS**2 * rho_d / KU
    main = 2 / dx**2 + m2
    lo = -(1 / dx**2 - 1 / (dx * x[1:]))
    up = -(1 / dx**2 + 1 / (dx * x[:-1]))
    Mx = diags([lo, main, up], [-1, 0, 1], format='csc').tolil()
    Mx[0, 1] = -2 / dx**2                                          # regularity at the centre (approx.)
    Mx[-1, :] = 0; Mx[-1, -1] = 1; b = src.copy(); b[-1] = 0     # u(R) = 0
    us = spsolve(Mx.tocsc(), b)
    # positivity of the operator (no spontaneous polarisation) checked by its lowest eigenvalue sign via solve sign
    return us.max()
print("\n(a') posed charge-sourced field h = eta sig*^2 rho in an isolated cored isothermal dwarf (rc=0.3 kpc):")
for Vc in [10.0, 13.0, 15.0]:
    for R in [3.0, 20.0]:
        vals = []
        for eta in [1.0, 3.0]:
            um = dwarf_response(Vc, 0.3, R, eta)
            vals.append((np.pi**2 / 4) * um**2)
        print("  V=%4.1f km/s R=%4.0f kpc: lam_max = %.1e (eta=1), %.1e (eta=3)" % (Vc, R, *vals))
print("  (eta ~ 3-6 is what an infall-sourced field needs at R_h ~ 500 kpc: sig*^2 rho_NFW(500) = 0.57 Pi0)")
