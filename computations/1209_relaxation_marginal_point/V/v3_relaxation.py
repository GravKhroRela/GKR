"""Q3 (+ Q2 attractor): slow stiffness zeta with feedback from the spontaneous field.
u = 1 - zeta = -eps ; d = 1 - zeta_inf ; k = kappa a0^2 ; time in units 1/gamma unless stated."""
import numpy as np
from scipy.integrate import solve_ivp

rng = np.random.default_rng(1209)


def ustar(d, k, g=1.0):
    return (-g + np.sqrt(g * g + 4 * k * g * d)) / (2 * k)


print("=== 1. One-variable model du/dt = g(d-u) - k (u)_+^2 ===")
print("fixed point u* = [-g + sqrt(g^2+4 k g d)]/(2k); eigenvalue -g - 2 k u*")
for d in [0.01, 0.5, 1.0]:
    for k in [1e0, 1e2, 1e4, 1e6, 1e8]:
        u = ustar(d, k)
        print(f"d={d:5} k/g={k:8.0e}: u*={u:.4e}  sqrt(g d/k)={np.sqrt(d/k):.4e}  eig={-1-2*k*u:.3e}")

print("\nRobustness: zeta_inf in [0,0.99], 200 random ICs zeta0 in [-1,3], k/g = 1e4")
k = 1e4
worst = 0
for zinf in np.linspace(0, 0.99, 12):
    d = 1 - zinf
    us = ustar(d, k)
    for z0 in rng.uniform(-1, 3, 200):
        f = lambda t, y: [(d - y[0]) - k * max(y[0], 0) ** 2]
        sol = solve_ivp(f, [0, 30], [1 - z0], method="LSODA", rtol=1e-10, atol=1e-14)
        worst = max(worst, abs(sol.y[0, -1] - us) / us)
print(f"max relative deviation from u* after t=30/g over all runs: {worst:.2e}")
print("u* range over zeta_inf in [0,0.99] at k/g=1e4:",
      f"{ustar(0.01,k):.3e} .. {ustar(1.0,k):.3e}")

print("\n=== 2. Thermodynamic sign of kappa ===")
print("E(a;zeta) = (zeta-1) a^2/2 + |a|^3/(3 a0): dE/dzeta|_a = a^2/2 > 0.")
print("Relaxational dynamics dzeta/dt = -Gamma dE_tot/dzeta gives feedback -Gamma a_sp^2/2: kappa = -Gamma/2 < 0")
for kk in [-1.0, -10.0]:
    d = 0.3
    f = lambda t, y: [(d - y[0]) - kk * max(y[0], 0) ** 2]
    sol = solve_ivp(f, [0, 3], [0.3], rtol=1e-9, events=None)
    print(f"kappa a0^2/gamma={kk}: u(t=3)={sol.y[0,-1]:.3e} (runaway away from threshold if diverging)")

print("\n=== 3. Two-variable model: polarization p with relaxation time tau ===")
print("tau dp/dt = u p - p^2 (gradient flow of E) ; du/dt = (d-u) - k p^2")
for d, k in [(0.5, 1e4), (0.05, 1e4)]:
    us = ustar(d, k)
    for tau in [1e-4, 1e-2, 1, 100]:
        J = np.array([[-us / tau, us / tau], [-2 * k * us, -1.0]])
        ev = np.linalg.eigvals(J)
        f = lambda t, y: [(y[1] * y[0] - y[0] ** 2) / tau, (d - y[1]) - k * y[0] ** 2]
        sol = solve_ivp(f, [0, 200 + 50 * tau], [1e-6, d], method="LSODA", rtol=1e-9, atol=1e-14)
        print(f"d={d} k={k:.0e} tau={tau:g}: eig={np.round(ev,4)}  final (p,u)=({sol.y[0,-1]:.4e},{sol.y[1,-1]:.4e}) u*={us:.4e}"
              f"  min u during run={sol.y[1].min():.3e}")

print("\n=== 4. Delay in the feedback: du/dt = (d-u) - k u(t-td)_+^2 (fast p) ===")
print("linear: x' = -a x - b x(t-td), a=g=1, b=2 k u*. Hopf if b>a at td_c = arccos(-a/b)/sqrt(b^2-a^2)")


def dde(d, k, td, T=60, dt=None):
    dt = dt or min(td / 50, 1e-3)
    n = int(T / dt); m = max(int(round(td / dt)), 1)
    u = np.empty(n + 1); u[0] = d
    for i in range(n):
        ud = u[i - m] if i >= m else d
        u[i + 1] = u[i] + dt * ((d - u[i]) - k * max(ud, 0) ** 2)
    return u


for d, k in [(0.5, 1e4), (0.5, 1e2)]:
    us = ustar(d, k); b = 2 * k * us; a = 1.0
    tdc = np.arccos(-a / b) / np.sqrt(b * b - a * a)
    print(f"d={d} k={k:.0e}: u*={us:.3e} b={b:.3e} td_c={tdc:.3e} (1/gamma units)")
    for fac in [0.5, 2.0]:
        td = fac * tdc
        u = dde(d, k, td, T=40, dt=td / 40)
        tail = u[int(0.75 * len(u)):]
        print(f"   td={fac}*td_c: tail min/max u = {tail.min():.3e} / {tail.max():.3e}"
              f" (fraction of time at u<=0, i.e. depolarized: {(tail<=0).mean():.2f})")

print("\n=== 5. Feedback exponent: du/dt = (d-u) - k u^q ; u* ~ (d/k)^(1/q) ===")
for q in [1, 2, 3]:
    from scipy.optimize import brentq
    d, k = 0.5, 1e6
    us = brentq(lambda u: (d - u) - k * u ** q, 0, d)
    print(f"q={q}: u*={us:.3e}  (d/k)^(1/q)={(d/k)**(1/q):.3e}")

print("\n=== 6. Thermostat with energy conservation in an expanding background (Q2 attractor) ===")
print("C_eff(T) dT/dlnA = -n C T, C_eff = C + d|u_p|/dT,  u_p = R |eps_eff(T)|^3/6 for eps_eff<0")
LN2 = np.log(2)


def fT(T):
    x = 1 / (3 * T)
    return 1 - 3 * T * (x + np.log1p(np.exp(-2 * x)) - LN2)


def eps_eff(T, d):
    f = fT(T); return -d + 2 * f / (1 + f)


for R in [1e0, 1e3, 1e6]:
    d = 0.2; n = 1; C = 1.0
    def rhs(lnA, y):
        T = y[0]; h = 1e-6 * T
        up = lambda TT: R * max(-eps_eff(TT, d), 0) ** 3 / 6
        dup = (up(T - h) - up(T + h)) / (2 * h)  # d|u_p|/dT (>0 below T*)
        return [-n * C * T / (C + dup)]
    Tstar = 0.05343
    sol = solve_ivp(rhs, [0, 40], [3 * Tstar], rtol=1e-8, atol=1e-14, dense_output=True)
    for lnA in [2, 5, 10, 20, 40]:
        T = sol.sol(lnA)[0]
        print(f"R={R:.0e} ln(A)={lnA:3}: T/T*={T/Tstar:.3e}  eps_eff={eps_eff(T,d):+.4f}")
