"""P1, P3 (and the exponent set): the rotor law as a Dirac-point gap equation.
a0 = 1, B = 6.  Run: python3 -I v1_gap_critical.py > v1_gap_critical_out.txt
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from lib1228 import Gt, Gt_quad, s_of_y, U1_closed, law_parametric, B

np.set_printoptions(precision=6)
print("=== 0. Sanity: closed forms ===")
for y in [1e-3, 0.05, 0.3, 2.0]:
    print(f"y={y:7.3g}  Gt closed={Gt(y): .12e}  quad={Gt_quad(y): .12e}")
# law at lam=1 against eq:U1 and the rational law
for y in [1e-3, 0.02, 0.2, 1.0, 5.0]:
    gb, g, p = law_parametric(y)
    h = 1e-6
    dU = (U1_closed(p + h) - U1_closed(p - h)) / (2 * h) if p + h < 1 else np.nan
    rat = (g - gb) * (2 * g - gb) ** 2 - gb * (4 * g - 3 * gb)
    print(f"y={y:6.3g}  p={p:.6f}  g={g:.6e}  U1'(p)={dU:.6e}  rational-law residual={rat:.2e}")

print("\n=== 1. The law is a gap equation with an external source ===")
print("claim: y = y_b + lam*y*int N/E,  y_b = g_b/(2B),  i.e. g_b = 2B y (1 - lam*int N/E)")
for lam in [1.0, 0.6]:
    for y in [0.01, 0.1, 0.7]:
        kern = quad(lambda x: 3 * x / np.hypot(x, y), 0, 1 / 3)[0]
        gb, g, p = law_parametric(y, lam)
        print(f"lam={lam} y={y}:  int N/E={kern:.12f}  s(y)={s_of_y(y):.12f}  "
              f"y_b + lam*y*kern - y = {gb/(2*B) + lam*y*kern - y:.2e}")

print("\n=== 2. Zero-source gap for lam>1 (P1) ===")
print("gap eq lam*s(y)=1  ->  y0 = (lam^2-1)/(6 lam) exactly; pair amplitude d0 = y0")
for lam in [1.001, 1.01, 1.1, 1.5]:
    y0 = brentq(lambda y: lam * s_of_y(y) - 1.0, 1e-14, 10)
    eps = 2 * (1 - lam) / lam                # stiffness detuning of U_lam: U''(0) = (2-lam)/lam
    q0 = B * lam * y0 * s_of_y(y0)           # residual polarisation field (= residual field g at g_b = 0)
    print(f"lam={lam:6.3f}  y0={y0:.10f}  closed={(lam**2-1)/(6*lam):.10f}  eps={eps:+.6f}  "
          f"q0/(|eps| a0)={q0/abs(eps):.6f}  (exact (lam+1)/2 = {(lam+1)/2:.6f})")

# numerical check of U_lam''(0) = (2-lam)/lam via the Legendre transform
def U_lam(p, lam):
    d = p / B
    # stationarity d = lam*y*s(y)
    y = brentq(lambda y: lam * y * s_of_y(y) - d, 0, 1e6)
    return 2 * B**2 * (y * d + lam * Gt(y)) - p**2 / 2

for lam in [0.5, 1.0, 1.2]:
    h = 1e-4
    U2 = (U_lam(2 * h, lam) - 2 * U_lam(h, lam) + 0.0) / h**2  # U(0)=0, forward 2nd diff
    print(f"lam={lam}: U_lam''(0) numeric={U2:.5f}   (2-lam)/lam={(2-lam)/lam:.5f}")

print("\n additive deformation V_eps = eps q^2/2 + V(q), V = U1 - q^2/2 (article's eps_G):")
def Vp(q):
    h = 1e-7
    return (U1_closed(q + h) - U1_closed(q - h)) / (2 * h) - q
for e in [1e-4, 1e-3, 1e-2, 5e-2]:
    q0 = brentq(lambda q: Vp(q) - e * q, e * 1e-3, 0.99)
    print(f"|eps|={e:.0e}:  q0/(|eps| a0) = {q0/e:.6f}   (expected 1 - 3|eps|/4 = {1-0.75*e:.6f})")

print("\n=== 3. Critical exponents of the Dirac point (Landau with |q|^3) ===")
def q_of_gb(gb, eps):
    return brentq(lambda q: Vp(q) + eps * q - gb, 1e-14, 0.999)
# gamma: susceptibility at g_b -> 0 for eps > 0
for e in [1e-3, 1e-2, 1e-1]:
    gb = 1e-4 * e**2
    chi = q_of_gb(gb, e) / gb
    print(f"eps={e:.0e}: chi = q/g_b at g_b->0 = {chi:.4f}, 1/eps = {1/e:.4f}  -> G_eff/G = 1+chi")
# delta: at eps = 0
gbs = np.array([1e-8, 1e-6, 1e-4])
qs = np.array([q_of_gb(g, 0.0) for g in gbs])
print("eps=0: d ln q / d ln g_b =", np.round(np.diff(np.log(qs)) / np.diff(np.log(gbs)), 5), " (delta = 2 -> 0.5)")
# alpha: minimum energy for eps < 0
from scipy.optimize import minimize_scalar
def Vfun(q):
    return U1_closed(q) - q**2 / 2
for e in [1e-3, 1e-2]:
    r = minimize_scalar(lambda q: Vfun(q) - e * q**2 / 2, bounds=(0, 0.5), method="bounded",
                        options={"xatol": 1e-14})
    print(f"eps=-{e:.0e}: E_min = {r.fun:.6e}, -|eps|^3/6 = {-e**3/6:.6e}  (alpha = -1)")
# scaling collapse: g_b/(eps^2 a0) vs x = q/(eps a0) should be x + x^2 for small eps
print("scaling collapse (eps>0):  x=q/(eps a0) -> g_b/(eps^2 a0) vs x + x^2")
for e in [1e-4, 1e-2, 1e-1]:
    out = []
    for x in [0.3, 1.0, 3.0]:
        q = x * e
        out.append((Vp(q) + e * q) / e**2)
    print(f"  eps={e:.0e}: ", np.round(out, 5), " target", [0.39, 2.0, 12.0])
print("Widom gamma = beta(delta-1): 1 = 1*(2-1);  Rushbrooke alpha+2beta+gamma = -1+2+1 = 2")
print("crossover g_b* ~ eps^(beta*delta) a0 = eps^2 a0  ->  r* = r_M/eps (article's plateau end)")

print("\n=== 4. Thermal rotors (P3) ===")
C4 = quad(lambda u: 1 - np.tanh(u * u), 0, np.inf)[0]
print(f"C = int_0^inf (1 - tanh u^2) du = {C4:.6f}")
def one_minus_Dp(theta, kind):
    if kind == "lin":
        return 3 * quad(lambda D: 1 - np.tanh(D / theta), 0, 1 / 3, points=[theta, 10*theta], limit=400)[0]
    return 3 * quad(lambda D: 1 - np.tanh(D * D / theta), 0, 1 / 3, points=[np.sqrt(theta)], limit=400)[0]
for th in [1e-6, 1e-4, 1e-3, 2.4e-3]:
    print(f"theta={th:.1e}: 1-D'(lin)={one_minus_Dp(th,'lin'):.4e} (3 th ln2={3*th*np.log(2):.4e});"
          f"  1-D'(4st)={one_minus_Dp(th,'4'):.4e} (3C sqrt th={3*C4*np.sqrt(th):.4e})")
print("thermal detuning  eps_th = 2[1 - D'(0,theta)]  (=6 th ln2 linear, 6 C sqrt(th) four states)")
for emax, label in [(0.10, "SPARC upper bound"), (0.01, "article's thermal criterion g_wash=0.01a0"),
                    (1.3e-4, "article's own criticality requirement")]:
    th_lin = emax / (6 * np.log(2))
    th_4 = (emax / (6 * C4)) ** 2
    print(f"eps_th <= {emax:.1e} ({label}):  theta_lin <= {th_lin:.2e},  theta_4states <= {th_4:.2e}")

print("\n critical temperature for lam > 1 (linear spectrum, kernel tanh(E/theta), theta = 2 k_B T):")
for lam in [1.001, 1.01, 1.1, 1.5]:
    th_c = brentq(lambda th: lam * 3 * quad(lambda x: np.tanh(x / th), 0, 1 / 3, limit=200)[0] - 1,
                  1e-9, 10)
    y0 = (lam**2 - 1) / (6 * lam)
    print(f"lam={lam:6.3f}: theta_c={th_c:.6e} (approx (lam-1)/(3 lam ln2)={(lam-1)/(3*lam*np.log(2)):.6e});"
          f"  Delta0/(k_B T_c) = 2 y0/theta_c = {2*y0/th_c:.5f}  (2 ln2 = {2*np.log(2):.5f}, BCS 1.764)")
print(" four-state realisation (kernel tanh(Delta^2/theta)):")
for lam in [1.001, 1.01, 1.1]:
    th_c = brentq(lambda th: lam * 3 * quad(lambda x: np.tanh(x * x / th), 0, 1 / 3, limit=200)[0] - 1,
                  1e-14, 10)
    y0 = (lam**2 - 1) / (6 * lam)
    print(f"lam={lam:6.3f}: theta_c={th_c:.4e}  y0/sqrt(theta_c)={y0/np.sqrt(th_c):.5f}  (C={C4:.5f})")
print(" lam = 1 (the GKR vacuum): theta_c = 0 exactly (quantum critical point).")
print(" strong-field side: d_sat at y >> theta unchanged up to exp(-y/theta): a0 does not depend on theta.")
y, th = 0.2, 0.05
d_T = quad(lambda x: 3 * x * y / np.hypot(x, y) * np.tanh(np.hypot(x, y) / th), 0, 1 / 3)[0]
d_0 = quad(lambda x: 3 * x * y / np.hypot(x, y), 0, 1 / 3)[0]
print(f" y=0.2, theta=0.05: d(T)/d(0) - 1 = {d_T/d_0-1:.2e}  (exp(-2y/theta) = {np.exp(-2*y/th):.2e})")
