"""1217 / V - Q2. Can the hot halo tail hold the wall?  P_ext = sig*^2 int rho_h |lam'| dr  vs  F (1216).

Halo: inherited NFW, M200c = 1.0, 1.2, 1.5e12, Dutton & Maccio 2014 concentration (+-0.11 dex), charge = (1 - f_b) of it.
Hot component near the wall = this tail; sigma_r from the Jeans equation of the inherited halo (beta = 0 and 0.3).
Three kinetic states of the hot component (reading L1; in L2, P_ext = 0 identically):
  (K) collisionless, static, no trapped orbits (Jeans theorem: f = f_ext(E) on orbits connected to the exterior);
  (B) 'Boltzmann reservoir': fully relaxed, rho_h ~ exp(-Psi/s^2) everywhere with the exterior density held fixed
      (protocol's factor exp(sig*^2/s^2)) -- requires relaxation that a collisionless component does not have;
  (BM) Boltzmann with the mass budget: trapped hot mass limited by what is available.
Accretion: Fakhouri, Ma & Boylan-Kolchin 2010 (MNRAS 406, 2267), eq. 2.
"""
import numpy as np
from scipy.integrate import simpson, cumulative_trapezoid
from lib1217 import *

np.set_printoptions(linewidth=200)
HALOS = [1.0e12, 1.2e12, 1.5e12]
RADII = [180, 230, 262, 300, 480, 550]


def newton_phi(rgrid, Mfun):
    g = G * Mfun(rgrid) / rgrid**2
    return potential(rgrid, g)


def part_A():
    print("=== A. Inherited halo tail at the candidate wall radii (charge = (1-f_b) NFW) ===")
    print(f"rho_bar (Omega_m = {OM}) = {RHOBAR:.1f} Msun/kpc^3 ; Pi0 = {PI0:.4e} Msun (km/s)^2/kpc^3 ; N_inv (1216) = {N_INV:.4e}")
    for M200 in HALOS:
        for dc in [0.0, -0.11, +0.11]:
            hal = NFW(M200, c=c_DM14(M200) * 10**dc)
            # exhaustion radius if the labelled charge is the halo charge inside a wall at Rw (article's definition)
            rex = {}
            for Rw in [180.0, 300.0, 500.0]:
                Nl = hal.M_c(Rw)
                rex[Rw] = brentq(lambda x: x**2 * q_law(gb(x)) / G - Nl, 5, 3000)
            print(f"\nM200 = {M200:.2e}  c = {hal.c:5.2f}  R200 = {hal.R200:5.1f} kpc  rs = {hal.rs:5.1f} ; "
                  f"r_ex(wall at 180/300/500) = {rex[180.0]:.0f}/{rex[300.0]:.0f}/{rex[500.0]:.0f} kpc")
            print("   r    rho_c/rho_bar  sig_r(b=0) sig_r(b=.3)  P_out[Pi0](b=0)  x=s*^2/s_r^2  G(x)-1   P_ext^K thin  P_ext^B thin [Pi0]")
            for R in RADII:
                rc = hal.rho_c(R)
                s0 = np.sqrt(hal.sigr2(R, 0.0)); s3 = np.sqrt(hal.sigr2(R, 0.3))
                Pout = rc * s0**2
                x = SIGS**2 / s0**2
                print(f"  {R:4d}   {rc/RHOBAR:8.1f}      {s0:6.1f}     {s3:6.1f}       {Pout/PI0:8.3f}       {x:5.2f}     {Gplanar(x)-1:5.2f}"
                      f"     {Pout*(Gplanar(x)-1)/PI0:8.3f}     {Pout*np.expm1(x)/PI0:9.1f}")


def wall_integrals(hal, r0, w, beta=0.0):
    """P_ext for the 1216 wall family, kinetic states K and B; reference = outer edge of the wall R_ref = r0 + w."""
    Rref = r0 + w
    r = np.linspace(max(r0 - 5, 1.0), Rref, 4000)
    lam, lamp = step(r, r0, w)
    # gravity in the wall region: labelled charge N_inv + baryons (all inside r0 >= r_ex), Newtonian
    Phi = -G * (MB + N_INV) / r            # exact for r >= r_ex
    s2 = hal.sigr2(Rref, beta)
    rho_ref = hal.rho_c(Rref)
    y = (Phi[-1] - Phi + SIGS**2 * lam) / s2
    a = 1 - (r / Rref)**2
    fK = np.array([untrapped_factor(yy, aa) for yy, aa in zip(y, a)])
    rhoK = rho_ref * fK
    rhoB = rho_ref * np.exp(y)
    PK = -SIGS**2 * simpson(rhoK * lamp, x=r)
    PB = -SIGS**2 * simpson(rhoB * lamp, x=r)
    return PK, PB, rho_ref * s2, np.sqrt(s2)


def part_B():
    print("\n=== B. 1216 wall family (lam = 1 for r < r0, quintic step of width w), P_ext vs F (units Pi0) ===")
    print("K = collisionless untrapped (energy + angular-momentum criterion), B = Boltzmann reservoir; reference at r0 + w.")
    for M200 in HALOS:
        hal = NFW(M200)
        print(f"\nM200 = {M200:.2e} (c = {hal.c:.2f})")
        print("   r0    w   R_h |   F(1216) | s_ref  P_out(ref) | P_ext^K  P_ext^K/F |  P_ext^B   P_ext^B/F")
        for (r0, w), F in F1216.items():
            PK, PB, Pref, s = wall_integrals(hal, r0, w)
            print(f"  {r0:4d} {w:4d} {r0+w/2:5.0f} |  {F:7.2f}  | {s:5.1f}  {Pref/PI0:8.3f}  | {PK/PI0:7.3f}   {PK/PI0/F:7.4f} | {PB/PI0:9.1f}  {PB/PI0/F:8.1f}")


def part_C():
    """Mass budget, any kinetic state (reading L1).
    Exact bound: P_ext = sig*^2 int rho_h |lam'| dr <= sig*^2 max_wall rho_h.  For any ergodic hot component, rho_h(Psi) is
    decreasing in Psi = Phi - sig*^2 lam, which increases outward: rho_h decreases with r. Then for every r*:
    int rho_h|lam'| <= rho_h(0..r*) ... => minimal hot mass inside the domain for P_ext = F:
        M_min = min_{r*} (4 pi/3) r*^3 F / (sig*^2 (1 - lam(r*)))   (uniform core to r*, zero beyond: the cheapest monotone profile).
    Also: Boltzmann (isothermal s) normalised by the mass actually available."""
    print("\n=== C. Mass budget (L1, any ergodic kinetic state): minimal hot mass for P_ext = F, versus mass available ===")
    rs_ = np.linspace(1, 1500, 30000)
    print("   r0    w   R_h  F[Pi0] | rho_h,max >= F/sig*^2 [Msun/kpc^3]  (x rho_bar) | M_min [Msun]  at r*  | M_min / N_inv")
    Mmin = {}
    for (r0, w), F in F1216.items():
        lam, _ = step(rs_, r0, w)
        m = (4 * np.pi / 3) * rs_**3 * F * PI0 / (SIGS**2 * np.clip(1 - lam, 1e-12, None))
        i = np.argmin(m)
        Mmin[(r0, w)] = (m[i], rs_[i])
        print(f"  {r0:4d} {w:4d} {r0+w/2:5.0f} {F:6.2f} |   {F*PI0/SIGS**2:9.0f}  ({F*PI0/SIGS**2/RHOBAR:6.0f})              | {m[i]:.2e} {rs_[i]:6.0f} | {m[i]/N_INV:5.2f}")
    for M200 in HALOS:
        hal = NFW(M200)
        acc = 46.1e9 * (M200 / 1e12)**1.1 * (1 - FB) * 10
        print(f"  M200 = {M200:.1e}: unlabelled charge available (halo charge between the wall and 3 R200, + 10 Gyr mean accretion):", end="")
        for (r0, w) in [(180, 25), (250, 100), (250, 600)]:
            Rw = r0 + w
            av = max(hal.M_c(3 * hal.R200) - hal.M_c(Rw), 0) + acc
            print(f"  wall ({r0},{w}): {av:.2e} = {av/Mmin[(r0, w)][0]:.2f} M_min;", end="")
        print()
    return Mmin


def part_D():
    """Accretion: momentum delivered to the wall by charge crossing the step (L1): flux (Mdot/4piR^2) (sqrt(v^2+2 sig*^2) - v),
    x2 if every quantum also leaves again through the wall (steady through-flow; upper bound)."""
    print("\n=== D. Accretion pressure (L1; zero in L2). Fakhouri+2010 eq. 2, z = 0 ===")
    for M200 in HALOS:
        hal = NFW(M200)
        for kind, A in [("mean", 46.1), ("median", 25.3)]:
            Mdot = A * 1e9 * (M200 / 1e12)**1.1 * (1 - FB)          # Msun/Gyr of charge
            Mdot_u = Mdot / KPC_PER_KMS_GYR                          # Msun (km/s)/kpc
            out = []
            for (Rw, F) in [(192.0, 76.37), (300.0, 12.69), (550.0, 1.63)]:
                Vc = np.sqrt(G * hal.M(Rw) / Rw)
                vals = []
                for v in [Vc, np.sqrt(2) * Vc]:
                    P1 = Mdot_u / (4 * np.pi * Rw**2) * (np.sqrt(v**2 + 2 * SIGS**2) - v)
                    vals.append(P1)
                Pmax = 2 * max(vals)
                Mreq = F * PI0 / (2 * max(vals)) * Mdot
                out.append(f"R={Rw:3.0f}: {min(vals)/PI0:.3f}-{Pmax/PI0:.3f} Pi0 (F={F}; Mdot needed >= {Mreq:.1e}/Gyr)")
            print(f"  M200={M200:.1e} {kind:6s} Mdot_charge = {Mdot:.2e} Msun/Gyr | " + " | ".join(out))


if __name__ == "__main__":
    part_A()
    part_B()
    part_C()
    part_D()
