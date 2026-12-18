"""1217 / V - Q1. Extended wall identity with a second, unlabelled, collisionless charge component.

Energy (1216) + hot component: the hot component is unsupported, gravitates (adds g_h to the 'baryon side' g_b),
feels the latent-heat potential -eps sig*^2 lam (eps = 1 reading L1, eps = 0 reading L2), has Jeans pressures P_r, P_t.
Exact identity, for ARBITRARY profiles, residuals included:
   Pi(lam_c) + B + C - Jc_b + G_h - P_ext  =  int R_u u' dr - int rho R_M dr
   B = 2 K_u int u'^2/r,  C = int (2q/r)[(1-lam)V'(q) + (1-lam)^2 q]/4piG,  Jc_b = int rho (V'(q) - g_b),
   G_h = int rho g_h  (pull of the hot mass on the labelled charge),  P_ext = -eps sig*^2 int rho_h lam' dr.
   Jeans form: P_ext = eps [P_r(0) - P_r(inf) - int (2 beta P_r / r + rho_h g_tot) dr - int R_h dr].
Residuals: R_u = K_u(u''+2u'/r) - lam_u [Pi' - sig*^2(rho + eps rho_h) + P_q],
           R_M = lam V'(q) - (1-lam)^2 q - g_b - g_h + sig*^2 lam',
           R_h = rho_h(-g_tot + eps sig*^2 lam') - P_r' - 2 beta P_r / r.
"""
import numpy as np
from scipy.integrate import simpson, cumulative_trapezoid
from lib1217 import *

r = np.unique(np.concatenate([np.geomspace(1e-3, 5, 3000), np.linspace(5, 1500, 300000), np.geomspace(1500, 2e4, 20000)]))


def fields(r0=150.0, w=250.0):
    t = np.clip((r - r0) / w, 0, 1)
    s = t**3 * (10 - 15 * t + 6 * t**2)
    sp = 30 * t**2 * (1 - t)**2 / w
    spp = 60 * t * (1 - t) * (1 - 2 * t) / w**2
    u, up, upp = 1 - s, -sp, -spp
    lam = np.sin(np.pi * u / 2)**2
    lamu = (np.pi / 2) * np.sin(np.pi * u)
    return u, up, upp, lam, lamu, lamu * up


def check(eps, rho_h0, label, M0=1.0e12, a=60.0):
    u, up, upp, lam, lamu, lamp = fields()
    # labelled charge: arbitrary smooth profile (not in equilibrium)
    M = M0 * (r / (r + a))**3
    rho = 3 * M0 * a * r**2 / (r + a)**4 / (4 * np.pi * r**2)
    q = G * M / r**2
    # hot component: arbitrary profile, arbitrary sigma_r and beta (not in equilibrium)
    rho_h = rho_h0 / (1 + (r / 120.0)**2)**1.5
    sr2 = 110.0**2 * (1 + 0.3 * np.sin(r / 50.0)) * np.exp(-r / 3000)
    beta = 0.2 + 0.1 * np.tanh((r - 200) / 100)
    Pr = rho_h * sr2
    Prp = np.gradient(Pr, r, edge_order=2)
    Mh = cumulative_trapezoid(4 * np.pi * r**2 * rho_h, r, initial=0.0)
    gh = G * Mh / r**2
    g_b = gb(r)
    gtot = g_b + gh + q
    S = SIGS**2 * (rho + eps * rho_h)
    Ru = KU * (upp + 2 * up / r) - lamu * (dPi(lam) - S + Pq(lam, q))
    RM = lam * dcalV(q) - (1 - lam)**2 * q - g_b - gh + SIGS**2 * lamp
    Rh = rho_h * (-gtot + eps * SIGS**2 * lamp) - Prp - 2 * beta * Pr / r
    B = simpson(2 * KU * up**2 / r, x=r)
    C = simpson((2 * q / r) * ((1 - lam) * dcalV(q) + (1 - lam)**2 * q) / FOURPIG, x=r)
    Jcb = simpson(rho * (dcalV(q) - g_b), x=r)
    Gh = simpson(rho * gh, x=r)
    Pext = -eps * SIGS**2 * simpson(rho_h * lamp, x=r)
    Pext_J = eps * (Pr[0] - Pr[-1] - simpson(2 * beta * Pr / r + rho_h * gtot, x=r) - simpson(Rh, x=r))
    lhs = Pi(lam[0]) + B + C - Jcb + Gh - Pext
    rhs = simpson(Ru * up, x=r) - simpson(rho * RM, x=r)
    scale = Pi(lam[0]) + B + abs(C) + abs(Jcb) + Gh + Pext
    print(f"{label:34s} LHS = {lhs/PI0:12.6f} Pi0   RHS = {rhs/PI0:12.6f} Pi0   rel.err = {abs(lhs-rhs)/scale:.1e} |"
          f" P_ext = {Pext/PI0:9.4f} (Jeans form {Pext_J/PI0:9.4f})  G_h = {Gh/PI0:8.4f}")
    return lhs, rhs, Pext, Gh


if __name__ == "__main__":
    print("Q1: extended identity on arbitrary (non-equilibrium) profiles, units Pi0 =", f"{PI0:.4e} Msun (km/s)^2/kpc^3")
    for eps, lab in [(1, "L1"), (0, "L2")]:
        for rh0 in [0.0, 1e5, 1e6]:
            check(eps, rh0, f"{lab}, rho_h0 = {rh0:.0e} Msun/kpc^3")
    print("\nLimit rho_h -> 0: P_ext = G_h = 0 and the identity is that of 1216 (rows rho_h0 = 0).")


def virial_check():
    """Thin/broad wall, exact isothermal Jeans profile rho = rho0 exp(-Psi/s^2), Psi = Phi_law - sig*^2 lam:
    sig*^2 4pi int r^3 rho |lam'| = 2T - |W| - [4 pi r^3 P]_rmin^rmax  and the local bound P_ext <= sig*^2 max rho."""
    rr = np.linspace(1.0, 1200.0, 400000)
    g, _ = law_field(rr[::100])
    g = np.interp(rr, rr[::100], g)
    phi = potential(rr, g)
    for (r0, w) in [(180, 25), (250, 600)]:
        lam, lamp = step(rr, r0, w)
        s2 = 175.0**2
        rho = np.exp(-(phi - SIGS**2 * lam - (phi[-1])) / s2)
        P = rho * s2
        lhs = SIGS**2 * simpson(4 * np.pi * rr**3 * rho * (-lamp), x=rr)
        rhs = 3 * simpson(4 * np.pi * rr**2 * P, x=rr) - simpson(4 * np.pi * rr**3 * rho * g, x=rr) - (4 * np.pi * rr[-1]**3 * P[-1] - 4 * np.pi * rr[0]**3 * P[0])
        Pext = SIGS**2 * simpson(rho * (-lamp), x=rr)
        mx = SIGS**2 * rho[(lam > 1e-9) & (lam < 1 - 1e-9)].max()
        print(f"virial wall ({r0},{w}), s = 175: lhs = {lhs:.6e}  rhs = {rhs:.6e}  rel = {abs(lhs-rhs)/abs(lhs):.1e};  P_ext / (sig*^2 max_wall rho) = {Pext/mx:.3f} (<= 1)")


virial_check()
