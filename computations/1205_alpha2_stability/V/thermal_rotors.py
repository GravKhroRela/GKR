"""Q4 of dossier 1205 (verifier V): rotors at temperature T.

Reading of G used here (density of states 3*Delta on [0, 1/3], energy per system -sqrt(Delta^2+y^2),
vacuum subtracted):  G(y) = int_0^c 3 D [ D - E(D,y) ] dD,  E = sqrt(D^2+y^2), c = 1/3.
Thermal version: replace -E by the two-level free energy f_T(E) = -T ln(2 cosh(E/T)):
  G_T(y) = int_0^c 3 D [ f_T(E(D,y)) - f_T(D) ] dD     (G_T(0) = 0, G_0 = G).
Then  G_T''(0) = -3 int_0^c tanh(D/T) dD  and
  kappa(T) = F_T''(0) = 1 - 3 int_0^c tanh(D/T) dD = 3 T [ ln 2 - ln(1 + exp(-2c/T)) ]   (exact).
Moreau envelope of a quadratic: W_T(z) ~ kappa/(1+kappa) z^2/2 near 0, so in
  g_N = eps a + 12 eta a_rot W'(a/(6 a_rot))  the extra linear term is  eps_T = 2 eta kappa/(1+kappa).
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

C = 1.0 / 3.0


def logcosh2(x):
    x = abs(x)
    return x + np.log1p(np.exp(-2.0 * x))  # ln(2 cosh x)


def fT(E, T):
    return -E if T == 0 else -T * logcosh2(E / T)


def G_T(y, T):
    val, _ = quad(lambda d: 3.0 * d * (fT(np.sqrt(d * d + y * y), T) - fT(d, T)), 0.0, C,
                  epsabs=1e-16, epsrel=1e-12, limit=200)
    return val


def F_T(y, T):
    return 0.5 * y * y + G_T(y, T)


def kappa_closed(T):
    return 3.0 * T * (np.log(2.0) - np.log1p(np.exp(-2.0 * C / T)))


def kappa_quad(T):
    val, _ = quad(lambda d: np.tanh(d / T), 0.0, C, epsabs=1e-16, epsrel=1e-13)
    return 1.0 - 3.0 * val


def Fp_T(y, T):
    """F_T'(y) = y + G_T'(y),  G_T'(y) = -int 3 D tanh(E/T) y/E dD."""
    val, _ = quad(lambda d: 3.0 * d * np.tanh(np.sqrt(d * d + y * y) / T) / np.sqrt(d * d + y * y),
                  0.0, C, epsabs=1e-18, epsrel=1e-13, limit=200)
    return y - y * val


def Wp_T(z, T):
    """W_T'(z) = z - y*(z), y* root of y + F_T'(y) = z (F_T convex, checked in Q4c)."""
    ys = brentq(lambda y: y + Fp_T(y, T) - z, 0.0, z, xtol=1e-30, rtol=1e-14)
    return z - ys


def main():
    out = []
    p = out.append
    p("=== Q4a. kappa(T) = F_T''(0): closed form vs quadrature vs numerical 2nd derivative ===")
    for T in [1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0, 10.0]:
        k1, k2 = kappa_closed(T), kappa_quad(T)
        hstep = 1e-3 * max(T, 1e-2)
        k3 = (F_T(hstep, T) - 2 * F_T(0.0, T) + F_T(-hstep, T)) / hstep**2
        p(f"T={T:7.0e}  closed={k1:.8e}  quad={k2:.8e}  fd={k3:.6e}  3 ln2 T={3*np.log(2)*T:.6e}")
    p("High-T limit: kappa -> 1 - 1/(6T) + ... -> 1 (rotors switched off, eps_T -> 2 eta... i.e. W'' -> 1/2)")

    p("\n=== Q4b. effective eps_T = 2 kappa/(1+kappa) (eta = 1) and check on the envelope ===")
    for T in [1e-4, 1e-3, 1e-2]:
        k = kappa_closed(T)
        epsT = 2 * k / (1 + k)
        z = 1e-3 * T  # deep inside the analytic (y << T) region
        slope = Wp_T(z, T) / z  # W'(z)/z -> W''(0)
        p(f"T={T:.0e}: kappa={k:.5e}, kappa/(1+kappa)={k/(1+k):.5e}, W''(0) numeric={slope:.5e},"
          f" eps_T={epsT:.4e} (~6 ln2 T = {6*np.log(2)*T:.4e})")

    p("\n=== Q4c. convexity of F_T (needed for the envelope argument) ===")
    for T in [1e-3, 1e-2, 0.1]:
        ys = np.linspace(1e-4, 2.0, 400)
        hstep = 1e-4
        fpp = [(F_T(y + hstep, T) - 2 * F_T(y, T) + F_T(y - hstep, T)) / hstep**2 for y in ys]
        p(f"T={T:.0e}: min F_T'' on [1e-4,2] = {min(fpp):.4e}")

    p("\n=== Q4d. bound on T from |eps_T| <= eps_max ===")
    for emax in [1e-3, 6.3e-4, 6.3e-5]:
        Tmax = brentq(lambda T: 2 * kappa_closed(T) / (1 + kappa_closed(T)) - emax, 1e-12, 1.0)
        p(f"eps_max={emax:.1e}: T_max = {Tmax:.4e} (units of y) = {Tmax/C:.4e} Delta_max"
          f"  [linear estimate eps/(6 ln2) = {emax/(6*np.log(2)):.4e}]")
    p("Sign: kappa(T) > 0 for all T > 0 -> eps_T > 0 (Newtonian-leak side, never the unstable side).")
    p("Low-T law is LINEAR in T (not Boltzmann-suppressed) because the gap density 3*D*(1/D) = 3 per unit D"
      " extends to D = 0 (gapless spectrum).")

    p("\n=== Q4e. counter-check with a gapped spectrum: gaps on [D_min, 1/3], same weight 3 D ===")
    for dmin in [0.01, 0.05]:
        # tangency then requires renormalising the y^2/2 term; we only show the thermal kappa shift
        for T in [1e-3, 3e-3, 1e-2]:
            val, _ = quad(lambda d: 1.0 - np.tanh(d / T), dmin, C, epsabs=1e-18, epsrel=1e-12, limit=200)
            p(f"  Dmin={dmin}: T={T:.0e}  delta kappa = 3 int(1-tanh) = {3*val:.3e}"
              f"  ~ 3T e^(-2Dmin/T) = {3*T*np.exp(-2*dmin/T):.3e}")

    p("\n=== Q4f. full thermal law g_N = 12 W_T'(a/6) vs T=0 law with eps = eps_T (a0 = 1) ===")
    from rotor_function_check import Wp as Wp0
    for T in [1e-4, 1e-3]:
        k = kappa_closed(T)
        epsT = 2 * k / (1 + k)
        for gn in [1e-3, 1e-4, 1e-5]:
            aT = brentq(lambda a: 12.0 * Wp_T(a / 6.0, T) - gn, 1e-10, 1.0, xtol=1e-16, rtol=1e-12)
            ae = brentq(lambda a: epsT * a + 12.0 * Wp0(a / 6.0) - gn, 1e-12, 1.0, xtol=1e-18, rtol=1e-13)
            a0_ = brentq(lambda a: 12.0 * Wp0(a / 6.0) - gn, 1e-12, 1.0, xtol=1e-18, rtol=1e-13)
            p(f"  T={T:.0e} gN={gn:.0e}: a_thermal={aT:.5e}  a(eps_T)={ae:.5e}  a(T=0)={a0_:.5e}"
              f"  shift_thermal={aT/a0_-1:+.4f}  shift_eps_T={ae/a0_-1:+.4f}")

    p("\n=== Q4g. T_max from the FULL thermal law: |a_T/a_0 - 1| <= tol ===")
    p("(the linear term eps_T only acts for z = a/(6 a0) <~ T; above, the cubic law is restored)")
    for gn in [1e-3, 1e-4, 1e-5]:
        a0_ = brentq(lambda a: 12.0 * Wp0(a / 6.0) - gn, 1e-12, 1.0, xtol=1e-18, rtol=1e-13)
        row = []
        for tol in [0.10, 0.01]:
            def g(lT):
                T = 10.0**lT
                aT = brentq(lambda a: 12.0 * Wp_T(a / 6.0, T) - gn, 1e-10, 1.0, xtol=1e-16, rtol=1e-12)
                return abs(aT / a0_ - 1.0) - tol
            lT = brentq(g, -6, -1, xtol=1e-4)
            row.append(10.0**lT)
        z = a0_ / 6.0
        p(f"  gN={gn:.0e}: z0=a/(6a0)={z:.3e}; T_max(10%)={row[0]:.3e} (= {row[0]/z:.2f} z0, "
          f"{row[0]/C:.2e} Delta_max); T_max(1%)={row[1]:.3e} (= {row[1]/z:.2f} z0, {row[1]/C:.2e} Delta_max)")

    p("\n=== Q4h. alternative reading (unit density, level energy D*sqrt(D^2+y^2)): kappa ~ sqrt(T) ===")
    I, _ = quad(lambda u: 1.0 - np.tanh(u * u), 0.0, np.inf)
    p(f"  kappa_alt(T) = 3 int_0^c [1 - tanh(D^2/T)] dD ~ 3 I sqrt(T), I = int_0^inf (1 - tanh u^2) du = {I:.6f}")
    for T in [1e-4, 1e-3]:
        v, _ = quad(lambda d: 1.0 - np.tanh(d * d / T), 0.0, C, epsabs=1e-16, epsrel=1e-12)
        p(f"  T={T:.0e}: kappa_alt={3*v:.4e}  vs 3 I sqrt(T)={3*I*np.sqrt(T):.4e}  vs kappa (reading V) = {kappa_closed(T):.4e}")
    return "\n".join(out)


if __name__ == "__main__":
    print(main())
