"""1215 / V - Q2: pressure balance at a free wall, full stage-II stress, labels.

A. formula checks (calV, U1' = p + calV').
B. reduced energy E*(R) = min over the labelled charge (N_k fixed, confined to r<R by the latent step,
   |q|<=a0) of the domain energy, spherical, kappa = 0, sharp wall:
     E = int_dom [U1(q)/4piG + Pi(1) - sig*^2 rho] dV + E_Newton[rho_b + rho_c]  (+ K_u term)
   -> analytic minimiser (law + edge shell) checked against a direct numerical minimisation (SLSQP);
   -> dE*/dR checked by finite differences against the closed form.
C. same balance written as a momentum-flux budget across a slab (wall + edge pile) using the full
   stress: support tau_rr = U1(q)/4piG (1213/1214), gravitational Maxwell stress, penalty Pi(1).
D. tables: what each candidate can hold (K_u tension, latent step, outer dust, infall), per galaxy.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.integrate import quad
from lib1215 import *

np.set_printoptions(precision=4)
xg, wg = np.polynomial.legendre.leggauss(12)


def seg_int(f, a, b):
    x = 0.5 * (b - a) * xg + 0.5 * (a + b)
    return 0.5 * (b - a) * np.sum(wg * f(x))


def exterior(gal, R, Mc):
    """Newtonian energy outside the domain that depends on R: own field and cross term with baryons."""
    f = lambda r: (0.5 * (G * Mc / r**2)**2 + gal.gb(r) * G * Mc / r**2) * r**2 / G
    return -quad(f, R, np.inf, limit=200)[0]


def E_analytic(gal, R, Mc, with_pi=True):
    """law up to min(R, r_ex(Mc)), empty or edge shell beyond; returns E* (labelled charge all inside)."""
    # r_ex for this Mc: M_law(r_ex) = Mc
    from scipy.optimize import brentq
    rex = brentq(lambda r: gal.Mlaw(r)[0] - Mc, 1e-3, 1e5)
    r1 = min(R, rex)
    f_law = lambda r: (Vfun(q_law(gal.gb(r))) - gal.gb(r) * q_law(gal.gb(r))) * r**2 / G
    rr = np.concatenate([[1e-6], np.geomspace(1e-3, r1, 400)])
    E = sum(seg_int(f_law, rr[i], rr[i + 1]) for i in range(len(rr) - 1))
    if R > rex:   # empty polarised region, q = G Mc / r^2
        f_out = lambda r: (Vfun(G * Mc / r**2) - gal.gb(r) * G * Mc / r**2) * r**2 / G
        rr = np.geomspace(rex, R, 200)
        E += sum(seg_int(f_out, rr[i], rr[i + 1]) for i in range(len(rr) - 1))
    if with_pi:
        E += PI1 * 4 * np.pi / 3 * R**3
    return E + exterior(gal, R, Mc), rex


def dEdR_closed(gal, R, Mc, rex):
    qb = G * Mc / R**2
    gb = gal.gb(R)
    if R >= rex:
        return 4 * np.pi * R**2 * (U1(qb) / FOURPIG + PI1)
    qL = q_law(gb)[0]
    return 4 * np.pi * R**2 * ((Vfun(qL) + gb * (qb - qL)) / FOURPIG + qb**2 / (2 * FOURPIG) + PI1)


def E_numeric(gal, R, Mc, n=48):
    """direct minimisation over monotone M(r) on a grid; shell k carried at its outer edge."""
    r = np.concatenate([[0.0], np.geomspace(0.3, R, n)])
    def energy(dm):
        M = np.concatenate([[0.0], np.cumsum(dm)])
        E = 0.0
        for k in range(1, n + 1):
            Mk = M[k - 1]
            f = lambda x: (Vfun(np.minimum(G * Mk / x**2, A0 * (1 - 1e-12))) - gal.gb(x) * G * Mk / x**2) * x**2 / G
            a = max(r[k - 1], 1e-6)
            E += seg_int(f, a, r[k])
        return E / Mc
    # start: law then shell
    Ml = np.minimum(gal.Mlaw(r[1:]), Mc); Ml[-1] = Mc
    dm0 = np.diff(np.concatenate([[0.0], Ml]))
    cons = [{"type": "eq", "fun": lambda dm: (np.sum(dm) - Mc) / Mc}]
    # q <= a0 at every edge: G M_{k-1} / r_k^2 <= a0
    cons.append({"type": "ineq", "fun": lambda dm: 1 - G * np.concatenate([[0.0], np.cumsum(dm)[:-1]]) / r[1:]**2 / A0})
    best = None
    for start in [dm0, np.full(n, Mc / n), np.r_[np.zeros(n - 1), Mc]]:
        res = minimize(energy, start, method="SLSQP", bounds=[(0, Mc)] * n, constraints=cons,
                       options={"maxiter": 600, "ftol": 1e-13})
        if best is None or res.fun < best.fun:
            best = res
    return best.fun * Mc + PI1 * 4 * np.pi / 3 * R**3 + exterior(gal, R, Mc), best


if __name__ == "__main__":
    print("=== A. formula checks ===")
    p = np.linspace(1e-3, 0.99, 7) * A0; h = 1e-6 * A0
    print("max rel |calV'(num) - calV'|      =", np.max(np.abs((Vfun(p + h) - Vfun(p - h)) / (2 * h) / Vp(p) - 1)))
    print("max rel |calV''(num) - calV''|    =", np.max(np.abs((Vp(p + h) - Vp(p - h)) / (2 * h) / Vpp(p) - 1)))
    print("min calV'' on (0,a0)              =", Vpp(np.linspace(1e-6, 0.999, 2000) * A0).min(), "(>0: strictly convex)")
    print(f"rhobar = {RHOBAR:.2f} Msun/kpc^3, D = {D:.3e}, Pi(1) = {PI1:.3e} Msun(km/s)^2/kpc^3 (= sig*^2 x {PI1/SIGS**2/RHOBAR:.2f} rhobar)")

    print("\n=== B. reduced energy E*(R): labelled charge confined inside, kappa = 0, sharp wall ===")
    gal = SAMPLE[2]; Mc = gal.Mc
    print(f"{gal.name}: V_f = {gal.Vf:.1f} km/s, M_c(r_ex={gal.rex:.0f}) = {Mc:.3e}, area-law radius sqrt(G Mc/a0) = {np.sqrt(G*Mc/A0):.1f} kpc")
    for R in [60.0, 120.0, 250.0]:
        Ea, rex = E_analytic(gal, R, Mc)
        En, res = E_numeric(gal, R, Mc)
        print(f"  R={R:6.1f}: E*(law+shell) = {Ea:.6e}, E*(SLSQP n=48) = {En:.6e}, rel diff = {(En-Ea)/abs(Ea):+.2e}, success={res.success}")
    print("  finite-difference dE*/dR vs closed form [U1(q_b) or V(q_L)+g_b(q_b-q_L)+q_b^2/2]/4piG + Pi(1):")
    for R in [60.0, 100.0, 150.0, 179.0, 181.0, 250.0, 400.0]:
        e = 1e-3 * R
        Ep, rex = E_analytic(gal, R + e, Mc); Em, _ = E_analytic(gal, R - e, Mc)
        fd = (Ep - Em) / (2 * e); cf = dEdR_closed(gal, R, Mc, rex)
        print(f"   R={R:6.1f}  FD={fd:.5e}  closed={cf:.5e}  ratio={fd/cf:.6f}  (>0: energy falls when the wall retreats)")
    Rs = np.geomspace(np.sqrt(G * Mc / A0) * 1.001, 500, 25)
    Es = np.array([E_analytic(gal, R, Mc)[0] for R in Rs])
    print("  E*(R) monotonic increasing on [R_area, 500 kpc]:", bool(np.all(np.diff(Es) > 0)),
          f"; E*(500)-E*(R_area) = {Es[-1]-Es[0]:.3e} Msun(km/s)^2 = {(Es[-1]-Es[0])/Mc:.0f} (km/s)^2 per Msun of charge")

    print("\n=== C. same balance as a momentum-flux budget across the slab (wall + edge pile) ===")
    print("  force/area on slab = tau_rr(out) - tau_rr(in); tau = support U1(q)/4piG (inside only) + Pi (inside) + grav. Maxwell -(g)^2/8piG")
    for R in [80.0, 140.0, 179.0]:
        gb = gal.gb(R)[()] if np.ndim(gal.gb(R)) else gal.gb(R)
        qL = q_law(gb)[0]; qb = G * Mc / R**2
        tin = U1(qL) / FOURPIG + PI1 - (gb + qL)**2 / (2 * FOURPIG)
        tout = -(gb + qb)**2 / (2 * FOURPIG)
        F_stress = tout - tin
        F_energy = -dEdR_closed(gal, R, Mc, gal.rex) / (4 * np.pi * R**2)
        print(f"   R={R:6.1f}: stress budget {F_stress:.5e}, energy {F_energy:.5e}, ratio {F_stress/F_energy:.8f} (negative = inward)")

    print("\n=== D. who can hold the wall? (per unit area, Msun (km/s)^2 / kpc^3) ===")
    print(" P_in = U1(q_b)/4piG + Pi(1) + P_u, P_u = K_u/(2R^2) (1114 estimate of the K_u layer; Laplace tension adds INWARD)")
    print(" cold pile can return at most V(q_b)/4piG; dust crossing at speed v returns rho v (sqrt(v^2+2 sig*^2) - v) < sig*^2 rho")
    hdr = " galaxy     R   q_b/a0  q_b^2/8piG  V(q_b)/4piG   Pi(1)     P_u     deficit   rho_out(v->inf)  rho_out(v=V_f)  Mdot_min  Mc/t_H"
    print(hdr)
    for g in SAMPLE:
        for R in [g.rex, 2.5 * g.rex]:
            qb = G * g.Mc / R**2
            a, b = qb**2 / (2 * FOURPIG), Vfun(qb) / FOURPIG
            Pu = KU / (2 * R**2)
            Pin = a + b + PI1 + Pu
            deficit = Pin - b                     # after the best a cold pile can do
            v = g.Vf
            r_inf = deficit / SIGS**2 / RHOBAR
            r_vf = deficit / (v * (np.sqrt(v**2 + 2 * SIGS**2) - v)) / RHOBAR
            Mdot = 4 * np.pi * R**2 * deficit / (np.sqrt(2) * SIGS) / GYR      # Msun/Gyr, minimum over v (v -> 0)
            print(f" {g.name:8s} {R:5.0f}  {qb/A0:.4f}  {a:.2e}   {b:.2e}   {PI1:.2e}  {Pu:.2e}  {deficit:.2e}   {r_inf:7.1f} rb   {r_vf:7.1f} rb   {Mdot:.1e}  {g.Mc/13.8:.1e}")
    print(" (rb = rhobar; Mdot_min = 4piR^2 deficit/(sqrt2 sig*) = smallest infall of unlabelled dust that holds the wall, Msun/Gyr;")
    print("  Mc/t_H = order of the present accretion rate of the halo)")
