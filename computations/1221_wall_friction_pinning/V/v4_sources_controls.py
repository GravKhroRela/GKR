"""1221 / V - Q3 (orders of magnitude of each physical source of friction / pinning) and Q4 (controls under the damping
that Q1 requires).  MW walls of the 1216 family; F from lib1220.F_wall."""
import numpy as np
from lib1221 import *
import v2_growth_damped as V2

g = SAMPLE[2]
vmax = 0.1 * g.rex / 10.0 / KPC_PER_GYR_PER_KMS          # km/s
walls = [(180.0, 25.0), (180.0, 300.0), (180.0, 600.0)]
H = NFW(1.2e12, 0.0)
rho_edge = g.rho_law(g.rex)
print(f"v_max = {vmax:.2f} km/s; law density at r_ex = {rho_edge:.0f} Msun/kpc^3 = {rho_edge/RHOBAR_C:.1f} rho_bar")

print("\n=== Q3(a) collisional friction of a normal fraction (piston, v << sigma_n): P_fr = zeta rho_n sigma_n v, zeta = 2 ===")
for r0, w in walls:
    F = F_wall(g, r0, g.Mc, w)[0]
    for sn in [100.0, 351.0]:
        rho_req = F / (2 * sn * vmax)
        print(f"  r0={r0:.0f} w={w:4.0f} (R_h={r0+w/2:.0f}): F={F/PI0:6.2f} PI0, sigma_n={sn:4.0f} km/s -> rho_n >= {rho_req:.2e} Msun/kpc^3 "
              f"= {rho_req/RHOBAR_C:8.0f} rho_bar; available: law edge {rho_edge/RHOBAR_C:.0f}, NFW at R_h {H.rho_c(r0+w/2)/RHOBAR_C:.0f} rho_bar")

print("\n=== Q3(g) energy absorption by the charge oscillators (saturating resonances, article: E_par ~ 2e4 (km/s)^2) ===")
Esat = 2e4
qe = G * g.Mc / g.rex**2
d2V = (1 / s_of(qe) + 1 / s_of(qe)**3 - 2)
w0 = np.sqrt(FOURPIG * rho_edge * d2V)
for w, v in [(300.0, vmax), (25.0, 100.0), (300.0, 100.0)]:
    print(f"  omega_0 (parallel) at r_ex = {w0:.3f} km/s/kpc; adiabaticity omega_0 w / v for w = {w:.0f} kpc, v = {v:.1f} km/s: {w0*w/v:.2f}")
print(f"  retarding pressure <= rho E_sat = {rho_edge*Esat/PI0:.2f} PI0 at the law edge (one-shot: saturates) vs F = 1.6-76 PI0")

print("\n=== Q3(c) clock: friction <= Pi(1) = 0.5 PI0 even for a frozen clock (1218: clock carries only ~Pi) vs F >= 1.6 PI0 ===")

print("\n=== Q3(e) static disorder of the rotor medium (relative amplitude eps, correlation length a): coherent bound eps*e_loc,"
      " random sum suppressed by (a/w)^(3/2)(a/R) ===")
e_loc = SIGS**2 * rho_edge + PI0
for a in [1.0, 10.0, 1e-3, 1.6e-38]:      # kpc; last ~ Planck length
    supp = (a / 300.0)**1.5 * (a / 330.0)
    eps_req = 1.83 * PI0 / (e_loc * supp)
    print(f"  a = {a:8.1e} kpc: suppression {supp:.1e} -> eps required {eps_req:.1e} (F = 1.83 PI0, wide wall)")

print("\n=== Q4: frame of the damping.  If eta_u u_t is taken in the CLOCK frame, a domain moving at v_pec feels a drag ===")
for tau in [370.0, 742.0]:
    for (r0, w) in [(180.0, 600.0), (180.0, 100.0)]:
        I1, I2, Rh = mobility_integrals(r0, w)
        vpec = 600.0 * KPC_PER_GYR_PER_KMS        # kpc/Gyr
        Fdrag = tau * PI0 * vpec * 4 * np.pi * Rh**2 * I2           # Msun (km/s)^2/kpc
        Mtot = g.Mc + g.Mb
        acc = Fdrag / Mtot / GYR                                      # km/s per Gyr
        print(f"  tau_u={tau:4.0f} Gyr, wall r0={r0:.0f} w={w:.0f}: drag {Fdrag:.1e} Msun(km/s)^2/kpc -> galaxy decelerated by"
              f" {acc:.1e} km/s/Gyr (v_pec = 600 km/s lost in {600/acc*1e3:.1f} Myr); or domain lags: max domain speed "
              f"{vmax*1.0:.1f} km/s x (F/F) -> galaxy leaves its domain after {Rh/vpec:.2f} Gyr")

print("\n=== Q4: dwarfs and small halos with the same damping (growth model of v2, generous: gradient cost neglected) ===")
print("  M200(0)   tau_u | first local birth (z) | R(z=0) | R undamped | labelled/needed")
for M0, gal in [(3e10, None), (1e11, SAMPLE[0]), (4e11, SAMPLE[1])]:
    for tau in [0.03, 370.0, 742.0]:
        # birth time: integrate local growth only
        zs, tl = V2.tz_tables(9.0)
        from scipy.interpolate import interp1d
        z_of_t = interp1d(tl[-1] - tl, zs)
        Mz = mah(M0, list(zs), "median"); M_of_z = interp1d(zs, Mz)
        rgrid = np.geomspace(0.1, 300, 300); Gint = np.zeros_like(rgrid); t = 0; dt = 0.01 if tau > 1 else 0.0005; zb = None
        while t < tl[-1]:
            z = float(z_of_t(t)); Hh = NFW(float(M_of_z(z)), z)
            rho = Hh.rho_c(rgrid); q = G * Hh.M_c(rgrid) / rgrid**2
            A = (U1(q) + q**2 / 2) / FOURPIG - SIGS**2 * rho + PI0 * Ez(z)**2
            Gint += (np.pi**2 / 2) * np.clip(-A, 0, None) / (tau * PI0) * dt
            if (Gint >= 10).any():
                zb = z; break
            t += dt
        if gal is not None and tau > 1:
            R, Rmax, Mlab, rexn, _ = V2.run(tau, M0, "median", 9.0, dt=0.01)
            R0, _, Mlab0, _, _ = V2.run(0.03, M0, "median", 9.0, dt=0.0005)
            print(f"  {M0:.0e}  {tau:6.0f} |   z = {zb if zb is None else round(zb,2)}            | {R:6.0f} | {R0:6.0f}     | {Mlab/Mlab0:.2f}")
        else:
            print(f"  {M0:.0e}  {tau:6.2f} |   z = {zb if zb is None else round(zb,2)}")

print("\n=== Q4: groups (selection frontier needs walls / return): return drive and rates with tau_u = 370 Gyr ===")
for M in [5e12, 1.2e13, 2.5e13, 1e14, 1e15]:
    Hg = NFW(M, 0.0)
    R500 = (3 * M * 0.66 / (4 * np.pi * 500 * RHOCRIT0))**(1 / 3)
    for x in [0.5, 1.0, 2.0]:
        r = x * R500
        rho = Hg.rho_c(r); q = G * Hg.M_c(r) / r**2
        E1 = E_sel(1.0, rho, q); Ep1 = V(q) / FOURPIG - SIGS**2 * rho + PI0 / 4    # E'(1) > 0 -> polarised state unstable
        I = kink_I(rho, q)
        vsweep = (E1) / (370.0 * PI0 * max(I, 1e-9))           # wall sweeping a polarised region that should revert (E(1)>0)
        srate = (np.pi**2 / 2) * max(Ep1, 0) / (370.0 * PI0)
        print(f"  M={M:.1e} r={x:.1f} R500 ({r:5.0f} kpc): E(1)={E1/PI0:7.2f} PI0, E'(1)={Ep1/PI0:7.2f} PI0 -> "
              f"sweep speed {max(vsweep,0):6.1f} kpc/Gyr, local return rate {srate:.3f} /Gyr")
