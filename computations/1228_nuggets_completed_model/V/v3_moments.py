"""P4: the numbers of the law as moments of the layer distribution rho(Delta) (N(xi) = xi rho(xi)).
Law for general rho at lam = 1 (B = 1 here, scales quoted in units of B):
  d(y) = y int rho Delta / E,  g_b = 2B (y - d),  q = B d,  g = g_b + q.
Claims checked:
  criticality  int N/xi = int rho = 1 (normalisation);           y^3 coefficient = rho(0)/3 (slope)
  a_prof = B/(2 rho(0)) (slope only);  a_sat = B <Delta> (first moment);  a_sat/a_prof = 2 rho(0) <Delta>
  U1(a_sat)/a_sat^2 = 2<D^2>/<D>^2 - 1/2 ;  1 - p/a_sat ~ C4 a_sat^2/g^2 with C4 = 2<D^3>/<D>^3 (check)
  Tully-Fisher c in g = sqrt(a_prof g_b) + c g_b:  c = 1/2 - pf<Delta^-2> / (8 rho(0)^2)
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import gamma as G

def make_proj(d):
    """|n.m| projection in dimension d: x = sin(phi), density cos^(d-2) phi dphi / norm, Delta = x/d."""
    norm = quad(lambda p: np.cos(p) ** (d - 2), 0, np.pi / 2)[0]
    integ = lambda f: quad(lambda p: f(np.sin(p) / d) * np.cos(p) ** (d - 2) / norm, 0, np.pi / 2, limit=400)[0]
    w0 = 1.0 / norm
    r0 = d * w0
    # pf<D^-2> = d^2 [ int_0^1 (w - w0)/x^2 dx - w0 ]
    pfi = quad(lambda p: (np.cos(p) ** (d - 2) / norm - w0 * np.cos(p)) / np.sin(p) ** 2, 0, np.pi / 2, limit=400)[0]
    return integ, r0, 1.0 / d, d * d * (pfi - w0)

def make_unif(L):
    integ = lambda f: quad(lambda D: f(D) / L, 0, L, limit=400)[0]
    r0 = 1.0 / L
    return integ, r0, L, -r0 / L

def moments(integ):
    return [integ(lambda D, k=k: D**k) for k in range(0, 4)]

def law(y, integ, Bu=1.0):
    d = y * integ(lambda D: D / np.hypot(D, y))
    gb = 2 * Bu * (y - d)
    return gb, gb + Bu * d, Bu * d

cases = {"uniform d=3, L=1/3": make_unif(1 / 3), "uniform L=1": make_unif(1.0)}
for dd in (2, 3, 4):
    cases[f"projection d={dd}"] = make_proj(dd)

for name, (integ, r0, L, pf) in cases.items():
    m = moments(integ)
    a_prof, a_sat = 1 / (2 * r0), m[1]
    # deep-law check and Tully-Fisher coefficient from the law itself
    cs = []
    for y in [4e-3 * L, 2e-3 * L]:
        gb, g, q = law(y, integ)
        cs.append((g - np.sqrt(a_prof * gb)) / gb)
    c_num = 2 * cs[1] - cs[0]   # Richardson: correction linear in y
    c_pred = 0.5 - pf / (8 * r0**2)
    # saturation approach: 1 - q/a_sat vs a_sat^2/g^2
    gb, g, q = law(600.0 * L, integ)
    C4 = (1 - q / a_sat) * g**2 / a_sat**2
    print(f"--- {name}")
    print(f"  int rho = {m[0]:.6f} (criticality);  rho(0) = {r0:.6f};  <D> = {m[1]:.6f};  <D^2> = {m[2]:.6f}")
    print(f"  a_sat/a_prof = 2 rho(0)<D> = {2*r0*m[1]:.6f}   (d=2: 8/pi^2={8/np.pi**2:.6f}; d=4: 32/(3pi^2)={32/(3*np.pi**2):.6f})")
    print(f"  (B/a_prof)^2 = 4 rho(0)^2 = {4*r0**2:.4f};  (B/a_sat)^2 = 1/<D>^2 = {1/m[1]**2:.4f}")
    print(f"  2<D^2>/<D>^2 = {2*m[2]/m[1]**2:.6f};  U1(a_sat)/a_sat^2 = that - 1/2 = {2*m[2]/m[1]**2-0.5:.6f}")
    print(f"  C4 numeric (y=600L) = {C4:.4f};  2<D^3>/<D>^3 = {2*m[3]/m[1]**3:.4f}")
    print(f"  Tully-Fisher c: law -> {c_num:.5f};  1/2 - pf<D^-2>/(8 rho0^2) = {c_pred:.5f}")
print("\nuniform: 5/8 = 1/2 + 1/8, with pf<D^-2> = -rho0/L = -rho0^2 (criticality rho0 L = 1) -> c = 1/2 + 1/8 for any L")

print("\nP1 generalised: residual field for lam = 1 + t (eps = 2(1-lam)/lam) is |eps| a_prof, not |eps| a_sat")
for name, (integ, r0, L, pf) in cases.items():
    for lam in [1.0001, 1.001]:
        y0 = brentq(lambda y: lam * integ(lambda D: D / np.hypot(D, y)) - 1, 1e-14, 10 * L)
        eps = abs(2 * (1 - lam) / lam)
        q0 = y0  # B = 1 ; q0 = B lam F = B y0 by the gap equation
        m1 = integ(lambda D: D)
        print(f"  {name:20s} lam={lam}: q0/(|eps| a_prof) = {q0/(eps/(2*r0)):.5f} ; q0/(|eps| a_sat) = {q0/(eps*m1):.5f}")
