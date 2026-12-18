"""1215 / V - Q3: if the wall does not hold, how fast does it move and what does it do to the law?

Model (spherical, kappa = 0, cold degenerate charge whose heat leaves by evaporation, 1111/1117):
 1. gap phase: wall beyond the charge edge (selection radius R_w > r_ex) - nothing but the inertia of the
    state field resists: surface mass gamma/c^2, gamma ~ K_u / w, w ~ 4.4 (V_inf/V) R (article).
 2. snowplow phase: wall at the charge edge; the latent step (depth sig*^2) drags the edge charge; swept
    law charge (at rest) piles into a shell: d(M_s Rdot)/dt = -F(R),  M_s = M_c - M_law(<R),
    F = dE*/dR (v1, closed form, optionally + 4piR^2 K_u/2R^2). Swept charge is retained by the step while
    |Rdot| < sqrt(2) sig*. Heat of the inelastic sweep leaves by evaporation, each quantum carrying
    >= eps_b = sig*^2 + V_f^2 (1111): charge lost = dissipated energy / eps_b.
 3. consequences: rotation curve just outside the shell, lensing mass, end state (area law q_b = a0).
"""
import numpy as np
from scipy.integrate import solve_ivp
from lib1215 import *
from v1_wall_balance import dEdR_closed

VINF = 16.5      # km/s (article)


def run(gal, with_Pu=True, frac_stop=None):
    Mc, rex = gal.Mc, gal.rex
    Rarea = np.sqrt(G * Mc / A0)
    F = lambda R: dEdR_closed(gal, R, Mc, rex) + (4 * np.pi * R**2 * KU / (2 * R**2) if with_Pu else 0.0)
    Ms = lambda R: Mc - gal.Mlaw(R)[0]
    # analytic start (constant-force snowplow): x = v0 t, v0 = sqrt(F0 / m'), m' = dM_law/dR
    mp = 4 * np.pi * rex**2 * gal.rho_law(rex)[0]
    v0 = np.sqrt(F(rex) / mp)
    x0 = 1e-3 * rex; t0 = x0 / v0
    y0 = [rex - x0, -Ms(rex - x0) * v0, 0.0]     # R, p, dissipated energy
    def rhs(t, y):
        R, p, Ed = y
        m = Ms(R); v = p / m
        # dissipation rate of a perfectly inelastic sweep: (1/2) v^2 dm/dt, dm/dt = m' |v|
        mprime = 4 * np.pi * R**2 * gal.rho_law(R)[0]
        return [v, -F(R), 0.5 * v**2 * mprime * abs(v)]
    ev = lambda t, y: y[0] - 1.02 * Rarea
    ev.terminal = True
    sol = solve_ivp(rhs, [t0, 50 / GYR], y0, events=ev, max_step=0.02 / GYR, rtol=1e-8, atol=1e-6)
    return sol, v0, Rarea


if __name__ == "__main__":
    print("=== 1. gap phase (wall beyond the charge, only the state-field inertia resists) ===")
    for g in SAMPLE:
        Rw = 2.5 * g.rex
        qb = G * g.Mc / Rw**2
        Pin = U1(qb) / FOURPIG + PI1 + KU / (2 * Rw**2)
        w = 4.4 * VINF / g.Vf * Rw
        gam = KU / w
        acc = Pin * C**2 / gam                    # (km/s)^2/kpc
        d = Rw - g.rex
        t = d / C + C / acc                       # crude relativistic crossing
        print(f" {g.name:8s} R_w={Rw:5.0f} kpc, gap {d:4.0f} kpc: w={w:5.0f} kpc, gamma={gam:.2e}, a={acc:.2e} (km/s)^2/kpc,"
              f" c^2/a = {C**2/acc:6.0f} kpc, crossing ~ {t*GYR*1e3:5.1f} Myr")

    print("\n=== 2. snowplow phase from r_ex (charge edge) to the area law ===")
    for with_Pu in [False, True]:
        print(f" --- K_u layer pressure {'included' if with_Pu else 'omitted'} ---")
        for g in SAMPLE:
            sol, v0, Rarea = run(g, with_Pu)
            R, p, Ed = sol.y; t = sol.t * GYR
            Ms = g.Mc - g.Mlaw(R)
            v = -p / np.maximum(Ms, 1e-30)
            def t_at(frac):
                i = np.where(R <= frac * g.rex)[0]
                return t[i[0]] if len(i) else np.nan
            vmax = v.max()
            epsb = SIGS**2 + g.Vf**2
            f_ev = Ed[-1] / epsb / g.Mc
            # rotation curve bump just outside the wall, at R = 0.5 r_ex and at the end
            def bump(Rx):
                return np.sqrt(G * (g.Mbar(Rx) + g.Mc) / Rx) / g.Vf
            print(f" {g.name:8s} r_ex={g.rex:4.0f}: v0={v0:5.0f} km/s, v_max={vmax:5.0f} km/s (step holds charge below sqrt2 sig*={np.sqrt(2)*SIGS:.0f}),"
                  f" t(0.8 r_ex)={t_at(0.8):5.2f} Gyr, t(0.5 r_ex)={t_at(0.5):5.2f} Gyr, t(area law, R={Rarea:4.0f} kpc)={t[-1]:5.2f} Gyr;"
                  f" sweep heat/eps_b = {f_ev:.2f} M_c; V_c/V_f just outside wall: {bump(0.5*g.rex):.2f} at 0.5 r_ex, {bump(1.02*Rarea):.2f} at the end")

    print("\n=== 3. what the law zone looks like during the retreat (MW, K_u included) ===")
    g = SAMPLE[2]
    sol, v0, Rarea = run(g, True)
    R, p, Ed = sol.y; t = sol.t * GYR
    for tt in [0.25, 0.5, 1.0, 1.5, 2.0, 3.0]:
        if tt > t[-1]:
            break
        Rt = np.interp(tt, t, R)
        print(f"  t={tt:4.2f} Gyr: wall at {Rt:6.1f} kpc; law intact for r<{Rt:5.1f}; shell {g.Mc-g.Mlaw(Rt)[0]:.2e} Msun;"
              f" V_c(1.1 R)={np.sqrt(G*(g.Mbar(1.1*Rt)+g.Mc)/(1.1*Rt)):5.0f} km/s vs law {g.Vf:4.0f};"
              f" enclosed mass at r>r_ex unchanged (M_b+M_c={g.Mb+g.Mc:.2e})")
    print(f"  end: all charge in a shell at R={Rarea:.0f} kpc with q=a0 (area law), V_c just outside = {np.sqrt(G*(g.Mbar(Rarea)+g.Mc)/Rarea):.0f} km/s")

    print("\n=== 4. cooling-limited alternative: hot rim pressure ===")
    g = SAMPLE[2]
    rho = g.rho_law(g.rex)[0]
    Pin = dEdR_closed(g, g.rex, g.Mc, g.rex) / (4 * np.pi * g.rex**2)
    print(f"  MW at r_ex: rim needs sigma = sqrt(P_in/rho_law) = {np.sqrt(Pin/rho):.0f} km/s = {np.sqrt(Pin/rho)/g.Vf:.2f} V_f"
          f" (law needs sigma_p < 0.12 V_c; degenerate charge puts heat in a normal fraction <= 1e-9 that escapes, 1117)")
