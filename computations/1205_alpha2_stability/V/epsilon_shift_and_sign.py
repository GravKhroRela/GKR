"""Q1 of dossier 1205 (verifier V): sensitivity of the hybrid static law to eps = 1 - alpha_eff/2.

Static law (spherical, signed a):  g_N = h'(a),  h'(a) = eps*a + 12 a0 W'(a/(6 a0))   (eta=1, a_rot=a0)
Energy density of the static functional J = (1/4piG) int [h(|grad Phi|) - g_N . grad Phi]:
  h(a) = eps a^2/2 + 72 a0^2 W(a/(6 a0)).
Units: a0 = 1.
"""
import numpy as np
from scipy.optimize import brentq
from rotor_function_check import W, Wp


def hp(a, eps):
    s = np.sign(a)
    return eps * a + s * 12.0 * Wp(abs(a) / 6.0)


def h(a, eps):
    return 0.5 * eps * a * a + 72.0 * W(abs(a) / 6.0)


def all_roots(gn, eps, amax=50.0, n=40001):
    """All signed roots of h'(a) = gn on [-amax, amax] (bracketing on a dense log-symmetric grid)."""
    pos = np.logspace(-12, np.log10(amax), n // 2)
    grid = np.concatenate([-pos[::-1], [0.0], pos])
    f = np.array([hp(a, eps) - gn for a in grid])
    roots = []
    for i in range(len(grid) - 1):
        if f[i] == 0.0:
            roots.append(grid[i])
        elif f[i] * f[i + 1] < 0:
            roots.append(brentq(lambda a: hp(a, eps) - gn, grid[i], grid[i + 1], xtol=1e-18, rtol=1e-14))
    return roots


def main():
    out = []
    p = out.append
    p("=== Q1a. relative shift of a for eps != 0 (exact, full W) ===")
    p("delta = a(eps)/a(0) - 1 ; small-eps deep-MOND estimate: -eps/(2 sqrt(gN/a0))")
    p(f"{'gN/a0':>8} {'eps':>9} {'a(0)':>12} {'a(eps)':>12} {'delta':>10} {'estimate':>10} {'#roots':>6}")
    for gn in [1e-3, 1e-4, 1e-5]:
        a_ref = brentq(lambda a: hp(a, 0.0) - gn, 1e-12, 10.0, xtol=1e-20, rtol=1e-14)
        for eps in [1e-4, 1e-3, 1e-2, -1e-4, -1e-3, -1e-2]:
            roots = all_roots(gn, eps)
            # physical branch: global minimiser of h(a) - gN a among roots
            best = min(roots, key=lambda a: h(a, eps) - gn * a)
            d = best / a_ref - 1.0
            est = -eps / (2.0 * np.sqrt(gn))
            p(f"{gn:8.0e} {eps:9.0e} {a_ref:12.5e} {best:12.5e} {d:10.4f} {est:10.4f} {len(roots):6d}")
    p("\nMax |eps| for |delta| <= 10%, 5%, 1% (positive eps, exact solve):")
    for gn in [1e-3, 1e-4, 1e-5]:
        a_ref = brentq(lambda a: hp(a, 0.0) - gn, 1e-12, 10.0, xtol=1e-20, rtol=1e-14)
        row = []
        for tol in [0.10, 0.05, 0.01]:
            def g(le):
                eps = 10.0**le
                a = brentq(lambda a: hp(a, eps) - gn, 1e-14, 10.0, xtol=1e-20, rtol=1e-14)
                return abs(a / a_ref - 1.0) - tol
            le = brentq(g, -8, 0)
            row.append(f"{10**le:.2e}")
        p(f"  gN/a0={gn:.0e}: eps_max(10%,5%,1%) = {row}   (2*tol*sqrt(gN): "
          f"{2*0.1*np.sqrt(gn):.2e}, {2*0.05*np.sqrt(gn):.2e}, {2*0.01*np.sqrt(gn):.2e})")

    p("\n=== Q1b. eps > 0: Newtonian leak at very small gN (a -> gN/eps when gN << eps^2 a0) ===")
    for eps in [1e-3]:
        for gn in [1e-4, 1e-6, 1e-8, 1e-10]:
            a = brentq(lambda a: hp(a, eps) - gn, 1e-16, 10.0, xtol=1e-22, rtol=1e-14)
            p(f"  eps={eps:.0e} gN={gn:.0e}: a={a:.4e}  gN/eps={gn/eps:.4e}  sqrt(gN)={np.sqrt(gn):.4e}")

    p("\n=== Q1c. eps < 0: spontaneous field without source (gN = 0) ===")
    for eps in [-1e-4, -1e-3, -1e-2]:
        roots = all_roots(0.0, eps)
        nz = [r for r in roots if r > 0]
        a_s = nz[0]
        e_s = h(a_s, eps)
        p(f"  eps={eps:.0e}: roots(gN=0) = {['%.4e' % r for r in roots]}")
        p(f"     a_spont/a0 = {a_s:.6e}  (|eps| = {abs(eps):.1e}),  h(a_spont) = {e_s:.4e}"
          f"  vs -|eps|^3/6 = {-abs(eps)**3/6:.4e}  (<0: a=0 is NOT the minimum)")
        p(f"     h''(0) = eps < 0 -> loss of ellipticity for a < a_inflex; "
          f"h'(a)/a < 0 for a < a_spont")
        # inflection point where h''=0
        hpp = lambda a: (hp(a * 1.0001, eps) - hp(a * 0.9999, eps)) / (0.0002 * a)
        ai = brentq(hpp, abs(eps) * 1e-3, abs(eps) * 5)
        p(f"     inflection a_i = {ai:.4e} (deep-MOND estimate |eps|/2 = {abs(eps)/2:.4e})")
        # three-root window
        p(f"     multiple spherical branches for 0 < gN < gN_c = eps^2/4 = {eps**2/4:.3e}:"
          f" roots at gN=eps^2/8 -> {['%.3e' % r for r in all_roots(eps**2/8, eps)]}")

    p("\n=== Q1d. physical scales (a0 = 1.2e-10 m/s^2, G = 6.674e-11) ===")
    a0, G = 1.2e-10, 6.674e-11
    rho_c2 = 8.5e-27 * (2.998e8) ** 2
    for eps in [-1e-4, -1e-3, -1e-2]:
        e = abs(eps) ** 3 / 6 * a0**2 / (4 * np.pi * G)
        p(f"  eps={eps:.0e}: spontaneous a = {abs(eps)*a0:.2e} m/s^2; vacuum energy shift "
          f"-{e:.2e} J/m^3 = {e/rho_c2:.1e} rho_crit c^2; MW-like (M=6e10 Msun) radius where "
          f"sqrt(G M a0)/r = |eps| a0 : {np.sqrt(G*6e10*2e30/a0)/abs(eps)/3.086e22:.2f} Mpc")
    return "\n".join(out)


if __name__ == "__main__":
    print(main())
