"""1220 / V - Q2: recoil speed of the wall with the complete 1216 pressure (thin and wide walls) and the carried charge.

Snowplow from the charge edge r_ex (wall + swept shell, labelled charge at the law inside R):
    d(M_s v)/dt = -4 pi R^2 F(R) + A_acc,   M_s = M_c - M_law(R),  v = dR/dt < 0,
F(R) = Pi(1) + B + C - Jc from the 1216 identity (lib1220.F_wall), quintic step of fixed width w outside R
(w = 0: thin wall, no tension = lower bound of 1215's thin wall).  Retention by the latent step while |v| < sqrt2 sig*.
Accretion variants: none; absorbed infall (inward momentum Mdot_c * v_in, v_in = sqrt2 V_c); or the most favourable
sign (same magnitude outward).  Heat of the inelastic sweep -> evaporation fraction (1215: eps_b = sig*^2 + V_f^2).
Bump: V_c just outside the shell / law speed at the same radius.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from lib1220 import *

KMS_GYR = 1.0227            # kpc/Gyr per km/s
VRET = np.sqrt(2) * SIGS


def Vlaw(gal, R):
    return np.sqrt(R * (gal.gb(R) + q_law(gal.gb(R))))


def bump(gal, R):
    return np.sqrt(G * (gal.Mbar(R) + gal.Mc) / R) / Vlaw(gal, R)


def R_bump(gal, level):
    return brentq(lambda R: bump(gal, R) - level, 0.2 * gal.rex, gal.rex * 0.99999)


# Wide walls: a thin shell at lam = 1 is not held by the step (lam' = 0 there), so F_wall(w > 0) with a shell is not a
# consistent force once the charge is compressed (it even turns negative). Use instead the 1216 self-consistent values
# (charge in cold equilibrium inside the step, v3_flat_core_out.txt, MW): F as a function of the charge-edge radius r_c,
# held constant at its innermost tabulated value below (=> slower recoil: lower bound on the speed).
F1216_MW = {100.0: [(81.4, 49.65), (114.2, 32.00), (149.6, 22.36), (180.0, 17.31)],
            300.0: [(114.7, 7.29), (140.8, 6.25), (167.6, 5.19), (180.0, 4.44)],
            600.0: [(147.8, 2.37), (166.2, 2.19), (178.6, 1.99), (180.0, 1.83)]}


def F_of(gal, w):
    if w == 0.0:
        return lambda R: F_wall(gal, R, gal.Mc, 0.0)[0]
    tab = np.array(F1216_MW[w])
    return lambda R: PI0 * np.interp(R, tab[:, 0], tab[:, 1])


def run(gal, w, acc=0, Mdot_c=4.75e10):
    Mc, rex = gal.Mc, gal.rex
    Rarea = np.sqrt(G * Mc / A0)
    Fp = F_of(gal, w)
    mprime = lambda R: 4 * np.pi * R**2 * gal.rho_law(R)
    v0 = np.sqrt(Fp(rex) / gal.rho_law(rex))
    x0 = 1e-3 * rex
    Mdot = Mdot_c * GYR                   # Msun per kpc/(km/s)
    vin = np.sqrt(2) * gal.Vf
    def rhs(t, y):
        R, p, Ed = y
        R = max(R, 0.5 * Rarea)
        m = max(Mc - gal.Mlaw(R), 1e-6 * Mc)
        v = p / m
        dp = -4 * np.pi * R**2 * Fp(R) - acc * Mdot * vin
        return [v, dp, 0.5 * v**2 * mprime(R) * abs(v)]
    ev = lambda t, y: y[0] - 1.02 * Rarea
    ev.terminal = True
    y0 = [rex - x0, -(Mc - gal.Mlaw(rex - x0)) * v0, 0.0]
    sol = solve_ivp(rhs, [x0 / v0, 30 / GYR], y0, events=ev, max_step=0.005 / GYR, rtol=1e-8, atol=1e-3)
    return sol, v0, Rarea


if __name__ == "__main__":
    for gal in SAMPLE:
        R5, R10 = R_bump(gal, 1.05), R_bump(gal, 1.10)
        print(f"\n=== {gal.name}: r_ex = {gal.rex:.0f} kpc, M_c = {gal.Mc:.3e}, V_f = {gal.Vf:.0f} km/s, R_area = {np.sqrt(G*gal.Mc/A0):.1f} kpc;"
              f" bump 5% when the wall is at {R5:.1f} kpc ({R5/gal.rex:.3f} r_ex), 10% at {R10:.1f} kpc ===")
        print("   w(kpc) acc | F(r_ex)/PI0  v0   v_max  |v|>351? | t(5% bump) t(0.5 r_ex) t(area) [Gyr] | M_s at 5% bump, 0.5 r_ex | evap. | bump 0.5r_ex, end")
        for w in ([0.0, 100.0, 300.0, 600.0] if gal.name.startswith("MW") else [0.0]):
            for acc in ([0, 1, -1] if w in (0.0, 600.0) else [0]):
                sol, v0, Rarea = run(gal, w, acc)
                R, p, Ed = sol.y; t = sol.t * GYR
                Ms = gal.Mc - gal.Mlaw(R)
                v = -p / np.maximum(Ms, 1e-30)
                def t_at(Rx):
                    i = np.where(R <= Rx)[0]; return t[i[0]] if len(i) else np.nan
                vmax = v.max()
                tret = t_at(np.interp(VRET, v, R)) if vmax > VRET else np.nan
                epsb = SIGS**2 + gal.Vf**2
                Ms5 = gal.Mc - gal.Mlaw(R5); Ms50 = gal.Mc - gal.Mlaw(0.5 * gal.rex)
                F0 = F_of(gal, w)(gal.rex) / PI0
                flag = f"yes(t={tret:.2f})" if vmax > VRET else "no"
                print(f"   {w:5.0f} {acc:+d} | {F0:7.2f}  {v0:5.0f} {vmax:6.0f}  {flag:11s} | {t_at(R5):6.3f}   {t_at(0.5*gal.rex):6.3f}   {t[-1]:6.3f}"
                      f"     | {Ms5:.2e}, {Ms50:.2e} | {Ed[-1]/epsb/gal.Mc:5.2f} | {bump(gal, 0.5*gal.rex):.2f}, {bump(gal, 1.02*Rarea):.2f}")
    g = SAMPLE[2]
    print("\n=== accretion momentum vs wall force, MW (|Mdot_c v_in| / 4 pi R^2 F) ===")
    for Md in [2.1e10, 4.75e10, 6.1e10]:
        for w in [0.0, 600.0]:
            F = F_of(g, w)(g.rex)
            print(f"  Mdot_c = {Md:.2e} Msun/Gyr, w = {w:3.0f}: ratio at r_ex = {Md*GYR*np.sqrt(2)*g.Vf/(4*np.pi*g.rex**2*F):.3f}")
    print("\n=== MW recoil track, wide wall w = 600 kpc (1216 self-consistent F, lowest), no accretion ===")
    sol, v0, Rarea = run(g, 600.0, 0)
    R, p, Ed = sol.y; t = sol.t * GYR
    Ms = g.Mc - g.Mlaw(R); v = -p / np.maximum(Ms, 1e-30)
    for tt in [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0]:
        if tt > t[-1]: break
        Rt = np.interp(tt, t, R)
        print(f"  t = {tt:4.2f} Gyr: R = {Rt:6.1f} kpc, |v| = {np.interp(tt, t, v):5.0f} km/s, shell = {g.Mc - g.Mlaw(Rt):.2e} Msun"
              f" ({(g.Mc - g.Mlaw(Rt))/g.Mc*100:4.1f} % of M_c), V_c just outside / law = {bump(g, Rt):.3f}")
