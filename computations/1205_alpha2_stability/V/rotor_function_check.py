"""Independent check of the rotor function W_t for dossier 1205 (verifier V).

F(y) = y^2/2 + G(y),  G(y) = 3 * int_0^{1/3} D (D - sqrt(D^2 + y^2)) dD
W_t(z) = min_y [F(y) + (z - y)^2 / 2]   (Moreau envelope, global minimisation)

Closed form (by hand, checked numerically below):
  G(y) = c^3 - (c^2 + y^2)^{3/2} + |y|^3,  c = 1/3
Small y : F = |y|^3 - 9/8 y^4 + 27/16 y^6 + ...
Small z : W = z^3 - 45/8 z^4 + ...
Large z : W = z^2/4 - z/12 + 13/432 - 1/(108 z) + ...
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

C = 1.0 / 3.0


def G_quad(y):
    val, _ = quad(lambda d: d * (d - np.sqrt(d * d + y * y)), 0.0, C,
                  epsabs=1e-15, epsrel=1e-13)
    return 3.0 * val


def G(y):
    y = abs(y)
    return C**3 - (C * C + y * y) ** 1.5 + y**3


def F(y):
    return 0.5 * y * y + G(y)


def Fp(y):
    s = np.sign(y)
    y = abs(y)
    return s * (y - 3.0 * y * np.sqrt(C * C + y * y) + 3.0 * y * y)


def Fpp(y):
    y = abs(y)
    r = np.sqrt(C * C + y * y)
    return 1.0 - 3.0 * r - 3.0 * y * y / r + 6.0 * y


def ystar(z):
    """Minimiser of F(y) + (z-y)^2/2. F convex (checked) => unique root of y + F'(y) = z."""
    if z == 0.0:
        return 0.0
    s = np.sign(z)
    z = abs(z)
    hi = z + 1.0
    return s * brentq(lambda y: y + Fp(y) - z, 0.0, hi, xtol=1e-16, rtol=1e-15)


def W(z):
    y = ystar(z)
    return F(y) + 0.5 * (z - y) ** 2


def Wp(z):
    # envelope theorem: W'(z) = z - y*(z)
    return z - ystar(z)


def main():
    out = []
    p = out.append
    p("=== 1. closed form of G vs quadrature ===")
    for y in [1e-3, 0.05, 0.3, 1.0, 5.0]:
        p(f"y={y:8.3g}  G_quad={G_quad(y): .15e}  G_closed={G(y): .15e}  diff={G_quad(y)-G(y): .2e}")

    p("\n=== 2. convexity of F (F'' >= 0 ?) ===")
    ys = np.concatenate([np.linspace(0, 2, 20001), np.logspace(0, 4, 2000)])
    fpp = np.array([Fpp(y) for y in ys])
    p(f"min F''(y) on [0,1e4] = {fpp.min():.6e} at y = {ys[fpp.argmin()]:.4g}; F''(0) = {Fpp(0.0):.3e}")
    p("F''(0) = 1 - 3c = 0 exactly (tangency); F'' ~ 6y for small y.")

    p("\n=== 3. global vs local minimiser (sanity) ===")
    for z in [0.01, 0.1, 1.0, 10.0]:
        r = minimize_scalar(lambda y: F(y) + 0.5 * (z - y) ** 2, bounds=(-5 * z - 1, 5 * z + 1),
                            method="bounded", options={"xatol": 1e-14})
        p(f"z={z:6.3g}  y*(root)={ystar(z):.12f}  y*(bounded min)={r.x:.12f}")

    p("\n=== 4. small-z series: (W - z^3)/z^4 -> -45/8 = -5.625 ===")
    for z in [1e-2, 3e-3, 1e-3, 3e-4]:
        w = W(z)
        p(f"z={z:8.1e}  W/z^3={w/z**3:.10f}  (W-z^3)/z^4={(w-z**3)/z**4:.6f}")
    p("Next coefficient check: series by hand W = z^3 - 45/8 z^4 + c5 z^5;"
      " numerically fitted c5 below")
    zz = np.array([2e-3, 1e-3, 5e-4])
    c5 = [(W(z) - z**3 + 45 / 8 * z**4) / z**5 for z in zz]
    p("  (W - z^3 + 45/8 z^4)/z^5 = " + ", ".join(f"{v:.4f}" for v in c5))

    p("\n=== 5. large-z asymptote: W - (z^2/4 - z/12 + 13/432) vs -1/(108 z) ===")
    for z in [10.0, 30.0, 100.0, 1000.0]:
        rem = W(z) - (z * z / 4 - z / 12 + 13 / 432)
        p(f"z={z:7.1f}  remainder={rem: .6e}  -1/(108z)={-1/(108*z): .6e}  ratio={rem*(-108*z):.6f}")

    p("\n=== 6. solve g_N = 12 a0 W'(a/(6 a0)), eps = 0 ===")
    for gn in [1.0, 3.0, 10.0]:
        a = brentq(lambda a: 12.0 * Wp(a / 6.0) - gn, 1e-12, 10 * gn + 10, xtol=1e-15)
        p(f"g_N/a0={gn:5.1f}  a/a0={a:.6f}  (author: 1.67146, 3.86603, 10.9734)"
          f"  sqrt(gN)={np.sqrt(gn):.5f}  gN+1={gn+1:.5f}")
    p("Deep-MOND check: g_N = 1e-6 a0 ->")
    a = brentq(lambda a: 12.0 * Wp(a / 6.0) - 1e-6, 1e-12, 1.0, xtol=1e-18)
    p(f"  a/a0 = {a:.8e}, sqrt(g_N/a0) = {1e-3:.8e}")
    p("\n=== 7. high-acceleration residual a - g_N (eps = 0), side check ===")
    for gn in [1e2, 1e4, 1e6]:
        a = brentq(lambda a: 12.0 * Wp(a / 6.0) - gn, 1e-6, 2 * gn + 10, xtol=1e-12, rtol=1e-15)
        p(f"  g_N/a0={gn:.0e}: (a - g_N)/a0 = {a-gn:.6f}  (asymptote: 1 - 4 (a0/a)^2 -> 1; noise ~1e-5 at 1e6)")
    p("  => if the active phase extended to the Solar System, an extra constant radial acceleration ~a0 would remain.")
    return "\n".join(out)


if __name__ == "__main__":
    txt = main()
    print(txt)
