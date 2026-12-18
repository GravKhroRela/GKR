"""1217 / V - Q3. Cost on the law: unsupported hot mass inside the domain and shift of log g at 10, 30, 100 kpc.

The hot (unlabelled) mass is unsupported: it adds to the 'baryon side' of the law, g_N = g_b + G M_h(<r)/r^2,
g = g_N + q_law(g_N), while the observer's g_bar counts the baryons only. Shift: dlog g = log10 g(g_b + g_h) - log10 g(g_b).
Scenarios:
  (i)  minimal-mass configuration that holds the wall in L1 (uniform core to r*, v2 part C): a LOWER bound on M_h(<r)
       for every ergodic hot component (rho_h decreasing outward) -- strictly, M_h(<r) >= M_min (r/r*)^3 for r < r*;
  (ii) isothermal (Boltzmann) hot component of dispersion s, rho ~ exp(-Psi/s^2), Psi = Phi_law - sig*^2 lam, normalised
       so that P_ext = F (wall held), s = 80 ... 250 km/s;
  (iii) Boltzmann reservoir (protocol's picture): exterior density = inherited NFW tail, s = Jeans dispersion at the wall;
  (iv) transit population (collisionless, untrapped orbits from the tail), readings L1 (with step) and L2 (no step).
"""
import numpy as np
from scipy.integrate import simpson, cumulative_trapezoid
from lib1217 import *

RS = [10.0, 30.0, 100.0]
r = np.unique(np.concatenate([np.geomspace(0.01, 10, 600), np.linspace(10, 3000, 12000)]))
g0, q0 = law_field(r)
Phi = potential(r, g0)
WALLS = [((180, 25), 76.37), ((250, 100), 12.69), ((180, 600), 1.83), ((250, 600), 1.63)]


def dlogg(Mh_at):
    out = []
    for R, M in zip(RS, Mh_at):
        gN = gb(R) + G * M / R**2
        gA = law_field(np.array([R]))[0][0]
        gB = law_field(np.array([R]), extra_gN=G * M / R**2)[0][0]
        out.append(np.log10(gB / gA))
    return out


def fmt(Mh_at, d):
    return "  ".join(f"M(<{R:.0f})={M:.1e} d={x:+.3f}" for R, M, x in zip(RS, Mh_at, d))


def massprofile(rho):
    return cumulative_trapezoid(4 * np.pi * r**2 * rho, r, initial=0.0)


if __name__ == "__main__":
    print("Law at 10/30/100 kpc (no hot mass): g =", ", ".join(f"{law_field(np.array([R]))[0][0]/A0:.4f} a0" for R in RS),
          "; g_bar =", ", ".join(f"{gb(R)/A0:.4f} a0" for R in RS))
    print("Criterion C3: |dlog g| < 0.05 dex between 10 and 100 kpc (SPARC bias -0.012, scatter 0.13 dex)\n")

    print("(i) Minimal-mass configuration holding the wall (L1), lower bound on M_h(<r):")
    rs_ = np.linspace(1, 1500, 30000)
    for (w0, F) in WALLS:
        lam, _ = step(rs_, *w0)
        m = (4 * np.pi / 3) * rs_**3 * F * PI0 / (SIGS**2 * np.clip(1 - lam, 1e-12, None))
        i = np.argmin(m); Mmin, rstar = m[i], rs_[i]
        Mh = [Mmin * min(R / rstar, 1)**3 for R in RS]
        print(f"  wall {w0} F={F:5.2f}: M_min={Mmin:.2e} (r*={rstar:.0f})  " + fmt(Mh, dlogg(Mh)))

    print("\n(ii) Isothermal hot component holding the wall (P_ext = F), law potential + step, no self-gravity:")
    for (w0, F) in WALLS:
        lam, lamp = step(r, *w0)
        for s in [80.0, 120.0, 175.0, 250.0]:
            Psi = Phi - SIGS**2 * lam
            Rref = w0[0] + w0[1]
            shape = np.exp(-(Psi - np.interp(Rref, r, Psi)) / s**2)   # = 1 at the outer edge
            Pshape = -SIGS**2 * simpson(shape * lamp, x=r)
            norm = F * PI0 / Pshape                                    # exterior density at R_ref
            rho = norm * shape
            sel = r <= Rref
            Min = simpson(4 * np.pi * r[sel]**2 * rho[sel], x=r[sel])
            M = massprofile(rho)
            Mh = [np.interp(R, r, M) for R in RS]
            print(f"  wall {w0} s={s:5.0f}: rho_ext(R_ref)={norm:.2e} ({norm/RHOBAR:.0f} rho_bar), M_h(<R_ref)={Min:.2e}  " + fmt(Mh, dlogg(Mh)))

    print("\n(iii) Boltzmann reservoir: exterior = inherited NFW tail (M200 = 1.2e12), s = Jeans sigma_r at the outer edge:")
    hal = NFW(1.2e12)
    for (w0, F) in WALLS:
        lam, lamp = step(r, *w0)
        Rref = w0[0] + w0[1]
        s2 = hal.sigr2(Rref)
        Psi = Phi - SIGS**2 * lam
        rho = hal.rho_c(Rref) * np.exp(-(Psi - np.interp(Rref, r, Psi)) / s2)
        rho = np.where(r <= Rref, rho, hal.rho_c(r))
        M = massprofile(rho)
        Mh = [np.interp(R, r, M) for R in RS]
        print(f"  wall {w0} s={np.sqrt(s2):.0f}: M_h(<R_ref)={np.interp(Rref, r, M):.2e}  " + fmt(Mh, dlogg(Mh)))

    print("\n(iv) Transit population (collisionless, untrapped orbits fed by the NFW tail at R_ref, M200 = 1.2e12):")
    for (w0, F) in WALLS:
        Rref = w0[0] + w0[1]
        s2 = hal.sigr2(Rref)
        lam, lamp = step(r, *w0)
        for eps, lab in [(1, "L1"), (0, "L2")]:
            Psi = Phi - eps * SIGS**2 * lam
            PsiR = np.interp(Rref, r, Psi)
            sel = r < Rref
            fac = np.array([untrapped_factor((PsiR - p) / s2, 1 - (x / Rref)**2) for x, p in zip(r[sel], Psi[sel])])
            rho = np.concatenate([hal.rho_c(Rref) * fac, hal.rho_c(r[~sel])])
            M = massprofile(rho)
            Mh = [np.interp(R, r, M) for R in RS]
            rho100 = np.interp(100.0, r, rho)
            print(f"  wall {w0} {lab}: rho_h(100)={rho100:.0f} (NFW charge there {hal.rho_c(100.0):.0f})  " + fmt(Mh, dlogg(Mh)))
