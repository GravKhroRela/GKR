"""Q2 and Q3(b): central polarised domain under S for NFW clusters/groups (z = 0, DM14)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import brentq, minimize
from common import *

print(f"rho_sat = {RHO_SAT:.4e} Msun/kpc^3 ; pen(coex) = {PEN['coex']*RHOBAR_C:.1f} Msun/kpc^3 equiv. "
      f"(ratio {PEN['coex']*RHOBAR_C/RHO_SAT:.2e})")
# spontaneous birth from the frozen state needs Delta < -B_q with B_q = q_s^2/8piG -> (13/6 + 1/2) a0^2
print(f"spontaneous-birth density for q >= a0 (Delta_S < -a0^2/8piG): {RHO_SAT*(13/6+0.5)/(13/6):.4e} = "
      f"{(13/6+0.5)/(13/6):.3f} rho_sat")


def fmt(rg, R500):
    return ', '.join(f"[{a:.3g}, {b:.4g}] kpc ([{a/R500:.3g}, {b/R500:.3g}] R500)" for a, b in rg) or 'nowhere'


print("\n=== Q2: M200 list (DM14, z=0) ===")
rows = []
for M in [1e13, 3e13, 1e14, 4e14, 1e15, 1.3e15, 2e15]:
    n = NFW(M)
    R500 = n.R_delta(500)
    ra = r_qa0(n)
    line = f"M200={M:.1e} c={n.c:.2f} R200={n.R200:.0f} R500={R500:.0f} rs={n.rs:.0f} q0/a0={n.q0()/A0:.3f} r(q=a0)={ra:.1f}"
    print(line)
    res = {}
    for pn in ['birth', 'coex', 'return']:
        rg = neg_ranges(n, PEN[pn], saturate=True, rmin=1e-3)
        rg0 = neg_ranges(n, PEN[pn], saturate=False, rmin=1e-3)
        print(f"   pen {pn:6s}: S: {fmt(rg, R500)}")
        print(f"              v26.2: {fmt(rg0, R500)}")
        res[pn] = rg
    # density-only radius rho_c = rho_sat (+pen coex) for the q >= a0 part
    rp = brentq(lambda r: FC * n.rho(r) - RHO_SAT - PEN['coex'] * RHOBAR_C, 1e-4, n.R200)
    rp_sp = brentq(lambda r: FC * n.rho(r) - RHO_SAT * (13 / 6 + 0.5) / (13 / 6) - PEN['birth'] * RHOBAR_C, 1e-4, n.R200)
    Mc = FC * n.M(rp)
    print(f"   r_p (coex, rho_c = rho_sat + pen) = {rp:.2f} kpc ; r_p (spontaneous birth) = {rp_sp:.2f} kpc ; "
          f"charge in r_p = {Mc:.3e} ; supported capacity a0 r_p^2/G = {A0*rp**2/G:.3e} ; "
          f"q(r_p)/a0 = {FC*n.g(rp)/A0:.2f}")
    rows.append((M, n.c, rp, rp_sp, ra, Mc))
np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'q2_rows.npy'), np.array(rows))

print("\n=== Q2: Coma with c = 4 (as in 1126) ===")
for M in [1e15, 1.3e15, 2e15]:
    n = NFW(M, c=4.0)
    rp = brentq(lambda r: FC * n.rho(r) - RHO_SAT - PEN['coex'] * RHOBAR_C, 1e-4, n.R200)
    print(f"   M200={M:.1e} c=4: r_p = {rp:.2f} kpc, r(q=a0) = {r_qa0(n):.0f} kpc")

print("\n=== Q2 / Q3(b): group masses given as M500 (1124) ===")
for M5 in [5e12, 1.2e13, 2.5e13]:
    n = nfw_from_M500(M5)
    R500 = n.R_delta(500)
    print(f"M500={M5:.2e}: M200={n.M200:.3e} c={n.c:.2f} R500={R500:.0f} q0/a0={n.q0()/A0:.3f} r(q=a0)={r_qa0(n):.2f} kpc")
    for pn in ['birth', 'coex', 'return']:
        print(f"   pen {pn:6s}: S    : {fmt(neg_ranges(n, PEN[pn], True, 1e-4), R500)}")
        print(f"              v26.2: {fmt(neg_ranges(n, PEN[pn], False, 1e-4), R500)}")

# threshold mass for a polarisable zone outside the q >= a0 region (outer zone), S vs v26.2
print("\n=== threshold M500 for a polarisable zone with q < a0 ===")
for pn in ['birth', 'coex', 'return']:
    out = []
    for sat in [False, True]:
        def has(lm):
            n = nfw_from_M500(10**lm)
            ra = r_qa0(n)
            rg = neg_ranges(n, PEN[pn], sat, 1e-4)
            return any(b > 1.001 * max(ra, 1e-4) and (a > ra or b > ra) for a, b in rg if b > ra * 1.001)
        lo, hi = 12.0, 14.5
        for _ in range(35):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if has(mid) else (lo, mid)
        out.append(10**lo)
    print(f"   pen {pn}: v26.2 {out[0]:.3e}  S {out[1]:.3e}  shift {100*(out[1]/out[0]-1):+.2f} %")


# ------------------------------------------------------------------ K_u: 1D radial minimisation
def domain_with_Ku(M200, Rout_fac=0.5, N=500):
    """Minimise E[u] = int [K_u/2 u'^2 + e(lambda(u))] 4 pi r^2 dr, u(Rout) = 0,
    e(l) = l (U1S(q)+q_s^2/2)/4piG - l rho sigma^2 - l^2 q_s^2/8piG + D l/(1+l), D = 25.1 rhobar sigma^2."""
    n = NFW(M200)
    r = np.logspace(-1, np.log10(Rout_fac * n.R200), N)
    q = FC * n.g(r); qs = np.minimum(q, A0); rho = FC * n.rho(r)
    a = (U1S(q) + qs**2 / 2) / (4 * np.pi * G) - rho * SIG**2
    b = qs**2 / (8 * np.pi * G)
    D = PEN['birth'] * RHOBAR_C * SIG**2
    w = 4 * np.pi * r**2
    dr = np.diff(r); rm = 0.5 * (r[1:] + r[:-1]); wm = 4 * np.pi * rm**2

    def E(u):
        uu = np.append(u, 0.0)
        l = np.sin(np.pi * uu / 2)**2
        e = a * l - b * l**2 + D * l / (1 + l)
        de = (a - 2 * b * l + D / (1 + l)**2) * (np.pi / 2) * np.sin(np.pi * uu)
        du = np.diff(uu) / dr
        Eg = 0.5 * KU * np.sum(wm * du**2 * dr)
        tw = np.zeros_like(r); tw[:-1] += dr / 2; tw[1:] += dr / 2
        Ev = np.sum(w * e * tw)
        gv = np.zeros_like(uu)
        gv += w * de * tw
        gg = KU * wm * du
        gv[:-1] -= gg; gv[1:] += gg
        return Eg + Ev, gv[:-1]
    best = None
    for rp0 in [5, 20, 60]:
        u0 = np.where(r[:-1] < rp0, 1.0, 0.0)
        res = minimize(E, u0, jac=True, method='L-BFGS-B', bounds=[(0, 1)] * (N - 1),
                       options={'maxiter': 20000, 'ftol': 1e-15, 'gtol': 1e-12})
        if best is None or res.fun < best.fun:
            best = res
    u = np.append(best.x, 0)
    l = np.sin(np.pi * u / 2)**2
    rhalf = r[np.argmax(l < 0.5)] if np.any(l < 0.5) else np.nan
    return rhalf, best.fun, l[0]

print("\n=== central domain with K_u (lambda = 1/2 radius) vs local r_p ===")
for M in [1e13, 3e13, 1e14, 4e14, 1e15, 2e15]:
    rh, Emin, l0 = domain_with_Ku(M)
    print(f"   M200={M:.0e}: lambda(0)={l0:.3f}, r(lambda=1/2) = {rh:.2f} kpc, E_min = {Emin:.3e}")
