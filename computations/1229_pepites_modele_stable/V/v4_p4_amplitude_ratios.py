"""P4 - universal amplitude ratios at the Dirac critical point (units a0 = 1, energies in a0^2/4piG).
Order parameter q (charge/vacuum field), source g_b, control eps = U''(0) - 1.
Two deformations: (A) additive  V_eps(q) = V(q) + eps q^2/2 ;  (B) rotor activity  U_lam(p) = lam U1(p/lam) + (1-lam) p^2/(2 lam),
eps = 2(1-lam)/lam.  Law: g_b = V_eps'(q).
"""
import numpy as np
from scipy.optimize import brentq, minimize_scalar

def s_(p): return np.sqrt(1 - p)
def V(p): s = s_(p); return (1 - s)**3 * (5 / 3 + s)
def dV(p): s = s_(p); return 2 * p * (1 / s - 1)
def U1(p): return 0.5 * p**2 + V(p)
def d2(f, x, h=1e-6): return (f(x + h) - 2 * f(x) + f(x - h)) / h**2

def VA(eps): return lambda q: V(q) + eps * q**2 / 2
def VB(lam): return lambda q: lam * U1(q / lam) + (1 - lam) * q**2 / (2 * lam) - q**2 / 2 if q / lam < 1 else np.inf

print("(A) additive deformation")
print("   |eps|     chi+*eps    chi-*|eps|   chi+/chi-   q0/|eps|   E_min/(-|eps|^3/6)")
for e in [1e-1, 3e-2, 1e-2, 3e-3, 1e-3]:
    chip = 1 / d2(VA(e), 0.0, h=1e-4 * e)
    f = VA(-e)
    q0 = brentq(lambda q: dV(q) - e * q, 1e-3 * e, 0.999)
    chim = 1 / d2(f, q0, h=1e-4 * e)
    print(f"  {e:7.0e}   {chip*e:9.5f}   {chim*e:9.5f}   {chip/chim:9.5f}   {q0/e:8.5f}   {f(q0)/(-e**3/6):9.5f}")
print("(B) rotor-activity family")
for e in [1e-1, 1e-2, 1e-3]:
    lam_p = 2 / (2 + e); lam_m = 2 / (2 - e)          # eps = +e and -e
    fp, fm = VB(lam_p), VB(lam_m)
    chip = 1 / d2(fp, 0.0, h=1e-4 * e)
    q0 = minimize_scalar(fm, bounds=(1e-6, 0.5), method='bounded', options={'xatol': 1e-13}).x
    chim = 1 / d2(fm, q0, h=1e-4 * e)
    print(f"  eps=+-{e:6.0e}: chi+*eps={chip*e:.5f}  chi-*eps={chim*e:.5f}  ratio={chip/chim:.5f}  q0/eps={q0/e:.5f} (exact (lam+1)/2={(lam_m+1)/2:.5f})  E/(-e^3/6)={fm(q0)/(-e**3/6):.4f}")

print("Third-order transition: E(eps) = min_q V_eps(q); derivatives across eps = 0 (additive)")
def Emin(e):
    if e >= 0: return 0.0
    q0 = brentq(lambda q: dV(q) + e * q, 1e-4 * abs(e), 0.999)
    return VA(e)(q0)
h = 2e-3
for k, lab in [(1, "dE/de"), (2, "d2E/de2"), (3, "d3E/de3")]:
    def deriv(e0):
        if k == 1: return (Emin(e0 + h) - Emin(e0 - h)) / (2 * h)
        if k == 2: return (Emin(e0 + h) - 2 * Emin(e0) + Emin(e0 - h)) / h**2
        return (Emin(e0 + 2 * h) - 2 * Emin(e0 + h) + 2 * Emin(e0 - h) - Emin(e0 - 2 * h)) / (2 * h**3)
    print(f"  {lab}: at eps=-0.02 -> {deriv(-0.02):+.4f}   at eps=+0.02 -> {deriv(0.02):+.4f}")
print("  mean-field cubic Landau: E = -|eps|^3/6 (eps<0) -> E''' jumps by 1 (units a0^2/4piG); E'' continuous (= -|eps| -> 0)")
print("Critical isotherm amplitude: g_b/q^2 at eps=0 for q=1e-4 ->", dV(1e-4) / 1e-8)
print("Transverse stiffness on the ordered side: V_eps'(q0)/q0 =", (dV(0.01) - 0.01 * 0.01) / 0.01, "(=0 at q0: infinite transverse susceptibility)")
