"""1209 (E): relaxation to the marginal point zeta = U''_pol(0)/(4 pi G) = 1."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad, solve_ivp

C = 1/3
# ---------- zero-temperature rotor function ----------
def Gp0(y): return -3*y*np.sqrt(C*C + y*y) + 3*y*abs(y)
def make_Wtp(Fp):
    def Wtp(z):
        if z == 0: return 0.0
        hi = max(1.0, 2*abs(z))
        y = brentq(lambda y: Fp(y) + y - z, -hi, hi, xtol=1e-16, rtol=1e-14)
        return z - y
    return Wtp
def law(gN, eps, Wtp):
    return brentq(lambda a: eps*a + 12*Wtp(a/6) - gN, 1e-14, 1e6, xtol=1e-18, rtol=1e-13)

Wtp0 = make_Wtp(lambda y: y + Gp0(y))
print("Q1 stability vs zeta = 1 + eps")
for eps in [-1e-2, -1e-3]:
    a_sp = brentq(lambda a: eps*a + 12*Wtp0(a/6), 1e-9, 10)
    print(f"  eps={eps:+g}: spontaneous field a_sp/a0 = {a_sp:.4e}")
for eps in [1e-3, 1e-2, 1e-1]:
    gs = np.logspace(-7, 0, 300)
    a = np.array([law(g, eps, Wtp0) for g in gs])
    slope = np.gradient(np.log(a), np.log(gs))
    # acceleration where local slope crosses 0.75 (midway between MOND 0.5 and Newton 1)
    gx = gs[np.argmin(abs(slope - 0.75))]
    print(f"  eps={eps:+g}: MOND lost below g_N ~ {gx:.2e} a0 (estimate eps^2 = {eps**2:.1e})")

# ---------- Q2: thermal thermostat ----------
def Gp_T(y, T):
    # d/dy of G_T(y) = -3 int D [T ln cosh(E/T) - T ln cosh(D/T)] dD, E = sqrt(D^2+y^2)
    f = lambda D: D * np.tanh(np.sqrt(D*D + y*y)/T) * y/np.sqrt(D*D + y*y)
    return -3*quad(f, 0, C, limit=200)[0]
print("\nQ2 thermostat: bare deficit d, pinned T* = d/(3 ln2)")
for d in [1e-3, 1e-2, 1e-1]:
    Ts = d/(3*np.log(2))
    Fp = lambda y, Ts=Ts, d=d: (1-d)*y + Gp_T(y, Ts)
    # check F''(0) ~ 0
    h = 1e-6; c2 = (Fp(h) - Fp(-h))/(2*h)
    Wtp = make_Wtp(Fp)
    gs = np.logspace(-6, -1, 11)
    a = np.array([law(g, 0.0, Wtp) for g in gs])
    sl = np.gradient(np.log(a), np.log(gs))
    print(f"  d={d:g}: T*={Ts:.3e}  F''(0)={c2:+.2e}  local slope dln a/dln gN at gN=1e-6,1e-4,1e-2: "
          f"{sl[0]:.3f} {sl[4]:.3f} {sl[8]:.3f}  (MOND 0.5)  z_T*: gN~(6T*)^2={36*Ts**2:.1e}")

# ---------- Q3: generic self-organised relaxation ----------
print("\nQ3 generic relaxation: dzeta/dt = -gamma (zeta - zeta_inf) + kappa (1-zeta)_+^2")
def rhs(t, z, g, k, zi): return [-g*(z[0]-zi) + k*max(0.0, 1-z[0])**2]
for ratio in [1e2, 1e4, 1e6]:
    for zi in [0.0, 0.5, 0.99]:
        for z0 in [0.2, 1.5]:
            sol = solve_ivp(rhs, [0, 200], [z0], args=(1.0, ratio, zi), rtol=1e-10, atol=1e-12, method="LSODA")
            zf = sol.y[0, -1]
            pred = 1 - np.sqrt((1-zi)/ratio) if zi < 1 else 1
            print(f"  kappa/gamma={ratio:.0e} zeta_inf={zi:4.2f} z0={z0}: zeta*={zf:.6f}  eps*={zf-1:+.2e}  pred={pred-1:+.2e}")

print("\nQ4: |eps*| = sqrt((1-zeta_inf) gamma/kappa) <= 1e-3  =>  kappa/gamma >= 1e6 (1-zeta_inf)")
