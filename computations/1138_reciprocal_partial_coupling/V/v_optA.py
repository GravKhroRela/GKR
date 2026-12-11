"""Verifier V, dossier 1138.
Units: a0 = 1, r_M = sqrt(G M_b / a0) = 1, V_f^2 = a0 r_M = 1, 4 pi G absorbed:
fields in acceleration units, rho_hat = (r^2 q)'/r^2 = 4 pi G rho, P_hat = 4 pi G P.

Checks:
 (0) consistency of U1, V', psi_ph with the article (U1(1)=13/6, U1'(0.8)=2.78, U1'(0.9)=4.79,
     law vs parametric form, 'simple' MOND deviation <= 3.5 %).
 (1) Option A (n_vac = 0, X = k P_c): weight on the law profile w = g_b + q - k U1'(k q);
     Jeans pressure P(r) = int_r^inf rho w ; sigma^2/V_f^2 profile; positivity.
 (2) Cohesion correction: orbital pressure P_orb = P_Jeans - 2 pi G kappa k^2 rho^2.
 (3) Sensitivity: isothermal charge with constant sigma instead of the required profile.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad, solve_ivp


def Vp(p):
    return 2.0 * p * ((1.0 - p) ** -0.5 - 1.0)


def U1p(p):
    return p + Vp(p)


def U1(p):
    s = np.sqrt(1.0 - p)
    return p ** 2 * (4.0 * (2.0 + s) / (3.0 * (1.0 + s) ** 2) - 0.5)


def q_of_gb(gb):
    """Law: V'(q) = g_b  (equivalently g = g_b + psi_ph(g), q = psi_ph(g))."""
    if gb <= 0:
        return 0.0
    return brentq(lambda q: Vp(q) - gb, 0.0, 1.0 - 1e-15, xtol=1e-15, rtol=1e-14)


def psi_ph(g):
    return brentq(lambda p: U1p(p) - g, 0.0, 1.0 - 1e-15, xtol=1e-15, rtol=1e-14) if g > 0 else 0.0


# (0) consistency checks
print("== (0) constitutive checks")
print("U1(1) =", U1(1.0), " expected 13/6 =", 13 / 6)
print("U1'(0.8) =", U1p(0.8), " U1'(0.9) =", U1p(0.9))
h = 1e-6
for p in [0.1, 0.5, 0.9]:
    print(f"  dU1/dp numeric vs U1' at {p}: {(U1(p+h)-U1(p-h))/(2*h):.8f} {U1p(p):.8f}")
# parametric law of the article: g_N = 2B(y - D(y)), g = B(2y - D(y)), D = y(sqrt(1+9y^2)-3y), B=6
B = 6.0
maxdev = 0.0
for y in np.logspace(-4, 1.5, 200):
    D = y * (np.sqrt(1 + 9 * y * y) - 3 * y)
    gN = 2 * B * (y - D)
    g = B * (2 * y - D)
    q = q_of_gb(gN)
    maxdev = max(maxdev, abs(gN + q - g) / g)
    gsimple = 0.5 * gN + np.sqrt(0.25 * gN * gN + gN)
print("max rel. diff. law(V'(q)=g_b) vs parametric eq. loi:", maxdev)
dev = max(abs((gb + q_of_gb(gb)) / (0.5 * gb + np.sqrt(0.25 * gb * gb + gb)) - 1) for gb in np.logspace(-4, 3, 400))
print("max |law/simple - 1| =", dev)

# (1) option A
def make_profile(gb_func, r):
    gb = np.array([gb_func(x) for x in r])
    q = np.array([q_of_gb(x) for x in gb])
    lr = np.log(r)
    # rho_hat = (r^2 q)'/r^2 = q' + 2q/r
    dq = np.gradient(q, lr) / r
    rho = dq + 2 * q / r
    return gb, q, rho


def jeans(r, rho, w):
    """P(r) = int_r^inf rho w dr', with power-law tail extrapolation beyond r[-1]."""
    integrand = rho * w
    lr = np.log(r)
    f = integrand * r  # d/dlnr
    # cumulative from the outside
    P = np.zeros_like(r)
    acc = 0.0
    # tail: integrand ~ r^s
    s = np.log(integrand[-1] / integrand[-2]) / (lr[-1] - lr[-2])
    tail = -integrand[-1] * r[-1] / (s + 1.0)
    acc = tail
    P[-1] = acc
    for i in range(len(r) - 2, -1, -1):
        acc += 0.5 * (f[i] + f[i + 1]) * (lr[i + 1] - lr[i])
        P[i] = acc
    return P


r = np.logspace(-3, 3.5, 3000)
models = {
    "Hernquist a=0.2": lambda x: 1.0 / (x + 0.2) ** 2,
    "point mass": lambda x: 1.0 / x ** 2,
    "expo-sphere Rd=0.3": lambda x: (1 - np.exp(-x / 0.3) * (1 + x / 0.3 + 0.5 * (x / 0.3) ** 2)) / x ** 2,
}
print("\n== (1) option A: n_vac=0, X = k P_c ; required sigma^2/V_f^2 on the exact-law profile")
for k2 in [1.0, 0.95, 0.8, 0.5]:
    k = np.sqrt(k2)
    print(f"-- k^2 = {k2}  (deep-regime prediction sigma^2/V_f^2 = (1-k^2)/2 = {(1-k2)/2:.3f})")
    for name, f in models.items():
        gb, q, rho = make_profile(f, r)
        w = gb + q - k * U1p(k * q)
        P = jeans(r, rho, w)
        s2 = P / rho
        out = []
        for x in [0.01, 0.1, 0.3, 1, 3, 10, 30, 300]:
            i = np.argmin(abs(r - x))
            out.append(f"{x}:{s2[i]:.3f}")
        Vc2 = (gb + q) * r
        imin = np.argmin(w)
        print(f"   {name:20s} min w = {w.min():.2e}  sigma^2/V_f^2 at r/r_M -> " + " ".join(out))
        i10 = np.argmin(abs(r - 10))
        print(f"   {'':20s} sigma^2/Vc^2 at 1, 10 r_M: {s2[np.argmin(abs(r-1))]/Vc2[np.argmin(abs(r-1))]:.3f}, {s2[i10]/Vc2[i10]:.3f}")

# deep-regime check of weight: w = (1-k^2) q + (1-k^3) q^2 + ...
print("\nweight expansion check (k^2=0.8): q, w_exact, (1-k^2)q + (1-k^3)q^2")
k = np.sqrt(0.8)
for qq in [1e-3, 1e-2, 0.1]:
    gb = Vp(qq)
    w = gb + qq - k * U1p(k * qq)
    print(f"  {qq:g} {w:.6e} {(1-k*k)*qq + (1-k**3)*qq**2:.6e}")

# (2) cohesion: sigma_kappa^2 = 2 pi G kappa k^2 rho  (dimensional), MW-like scaling
G = 4.30091e-3  # pc (km/s)^2 / Msun
kappa = 0.1e6  # pc^2
for rho_phys in [1.5, 0.17, 0.07, 0.0065]:
    print(f"\n(2) rho = {rho_phys} Msun/pc^3 : sigma_kappa = sqrt(2 pi G kappa rho) = {np.sqrt(2*np.pi*G*kappa*rho_phys):.1f} km/s (times k)")

# (3) sensitivity: isothermal self-gravitating charge, point-mass baryons, deep regime
# charge felt weight w = g_b + q - k U1'(k q); hydrostatic: d ln rho/dr = -w/s2 with constant s2;
# Solve ODE for M_c(r): q = M/r^2 (units), rho_hat = M'/r^2
print("\n== (3) isothermal charge (constant sigma) with k^2 = 0.8, point-mass baryons:"
      " g vs law at several radii")
k = np.sqrt(0.8)
for s2 in [0.08, 0.1, 0.12]:
    # start at r0 with law values, integrate outward
    def rhs(x, y):
        M, lnrho = y
        qq = min(M / x ** 2, 0.999999)
        gb = 1.0 / x ** 2
        w = gb + qq - k * U1p(k * qq)
        return [x * x * np.exp(lnrho), -w / s2]
    x0 = 1.0
    q0 = q_of_gb(1.0)
    gbv, qv, rhov = make_profile(models["point mass"], r)
    i0 = np.argmin(abs(r - x0))
    sol = solve_ivp(rhs, [r[i0], 300], [q0 * r[i0] ** 2, np.log(rhov[i0])], rtol=1e-9, atol=1e-12,
                    dense_output=True)
    line = []
    for x in [1, 3, 10, 30, 100, 300]:
        M = sol.sol(x)[0]
        g = 1 / x ** 2 + M / x ** 2
        glaw = 1 / x ** 2 + q_of_gb(1 / x ** 2)
        line.append(f"{x}:{g/glaw-1:+.3f}")
    print(f"  sigma^2/V_f^2={s2}: g/g_law - 1 at r/r_M -> " + " ".join(line))
