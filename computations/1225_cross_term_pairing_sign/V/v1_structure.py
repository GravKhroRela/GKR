"""Dossier 1225 - verifier V. Q1: static energy of a labelled charge at activity lam, from the v27 action.

Units: 4 pi G = 1, a0 = 1 (fields q, X in units of a0; energies in a0^2/4piG).
Pieces of the static energy at fixed charge (Gauss constraint fixes q from rho):
  gravity (metric, Poisson with all mass):  -(g_b + q)^2 / 2
  rotors (Stage II, X = lam P_c, P_v = 0):  U_lam(lam q)
Checks:
  (1) U_lam(p) = lam R(p/lam) - p^2/2 with R = U1 + p^2/2 (perspective minus vacuum term), from the
      rotor Legendre construction with F_lam = y^2/2 + lam G(y); equals the article's polynomial.
  (2) e(lam) = -(g_b+q)^2/2 + U_lam(lam q) = lam V(q) - (1-lam)^2 q^2/2 - g_b q - g_b^2/2  (1216 energy).
  (3) bilinear bookkeeping: S = X = lam q, D = q - X. Gravity: -S^2/2 - S.D - D^2/2.
      Rotors (quadratic): +S^2/2 + S.D. Net: -D^2/2. The cross term is present in gravity and cancelled.
  (4) mutual coefficients: two pieces of the SAME label at activity lam -> -(1-lam)^2 ;
      host label (lam) vs dust of another label -> -1 (full Newton, both ways).
  (5) protocol's L2 formula = two-label mixture (fraction f fully supported + dust), quadratic -(1-f^2)/2.
  (6) thresholds with the pairing term, triplet, quartic sign; counterfactual (sign flipped).
"""
import numpy as np
from scipy.optimize import brentq, minimize_scalar

rng = np.random.default_rng(1225)


def s_of(p): return np.sqrt(1.0 - p)
def U1(p):                       # article eq. (U1), a0 = 1
    s = s_of(p); return p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)
def V(p): return U1(p) - p**2 / 2
def R(p): return U1(p) + p**2 / 2
def Gt(y): return y**3 - ((1 + 9 * y**2)**1.5 - 1) / 27      # rotor function (eq. Frot)
B = 6.0


def U_lam_poly(p, lam):          # article appendix polynomial, p = lam t(2-t)
    t = 1 - np.sqrt(1 - p / lam)
    return lam * (4 / 3 * t**2 * (3 - t) - lam / 2 * t**2 * (2 - t)**2)


def U_lam_legendre(p, lam):
    """R_lam(p) = 2B^2 * stationary value over y of [y p/B + lam G(y)] (local max branch), minus p^2/2."""
    d = p / B
    # stationary point: lam G'(y) = -d, G'(y) = 3y^2 - y sqrt(1+9y^2)  (decreasing on the branch)
    f = lambda y: lam * (3 * y**2 - y * np.sqrt(1 + 9 * y**2)) + d
    ymax = 1e3
    y = brentq(f, 0.0, 1.0 / np.sqrt(1 - 6 * d / lam) * d / lam * 2 + 1e-12) if d > 0 else 0.0
    return 2 * B**2 * (y * d + lam * Gt(y)) - p**2 / 2


def U_lam(p, lam): return lam * R(p / lam) - p**2 / 2


out = []
P = out.append

# (1) identity U_lam(lam q) = lam U1(q) + lam(1-lam) q^2/2, three constructions
P("(1) rotor potential at activity lam")
worst = 0.0
for lam in (0.05, 0.3, 0.5, 0.7, 0.95, 1.0):
    for q in (1e-3, 0.02, 0.1, 0.4, 0.8, 0.97):
        a = U_lam(lam * q, lam)
        b = U_lam_poly(lam * q, lam)
        c = U_lam_legendre(lam * q, lam)
        d = lam * U1(q) + lam * (1 - lam) * q**2 / 2
        worst = max(worst, abs(a - d) / abs(d), abs(b - d) / abs(d), abs(c - d) / abs(d))
P(f"    max rel. dev. (perspective, polynomial, Legendre of F_lam vs lam U1 + lam(1-lam)q^2/2): {worst:.2e}")
P("    small-field stiffness in X: U_lam(X) ~ (2-lam) X^2/(2 lam); linear support per unit mass = lam(2-lam) q")
for lam in (0.25, 0.5, 0.75):
    X = 1e-4 * lam
    k = 2 * U_lam(X, lam) / X**2
    P(f"    lam={lam}: 2U/X^2 = {k:.6f}  vs (2-lam)/lam = {(2-lam)/lam:.6f}")

# (2) energy at fixed charge from the action pieces
P("(2) e(lam) = -(g_b+q)^2/2 + U_lam(lam q)  vs  1216: lam V - (1-lam)^2 q^2/2 - g_b q - g_b^2/2")
worst = 0.0
for _ in range(200):
    lam, q, gb = rng.uniform(0.01, 1), rng.uniform(1e-4, 0.95), rng.uniform(0, 5)
    e_action = -(gb + q)**2 / 2 + U_lam(lam * q, lam)
    e_1216 = lam * V(q) - (1 - lam)**2 * q**2 / 2 - gb * q - gb**2 / 2
    worst = max(worst, abs(e_action - e_1216) / (abs(e_1216) + 1e-30))
P(f"    max rel. dev. over 200 random (lam, q, g_b): {worst:.2e}")
P("    d e/d lam at fixed q contains no gravitational term: d/dlam[-(g_b+q)^2/2] = 0 (q fixed by Gauss at given rho)")

# (3) bilinear bookkeeping, coefficients of S^2, S.D, D^2 (in units of 1/(4piG), quadratic order)
P("(3) quadratic bookkeeping with S = X = lam q (supported field) and D = q - X")
def quad_coeffs(fun):
    # fit fun(S, D) = a S^2 + b S D + c D^2 by three probes
    a = fun(1.0, 0.0); c = fun(0.0, 1.0); b = fun(1.0, 1.0) - a - c
    return a, b, c
for lam in (0.3, 0.6):
    # gravity: -(S+D)^2/2 ; rotors (quadratic part): lam R2(q) - X^2/2 with R2(q) = q^2, q = S + D, and lam = S/q
    grav = quad_coeffs(lambda S, D: -(S + D)**2 / 2)
    # rotor quadratic: lam q^2 - (lam q)^2/2 = S q - S^2/2 = S^2/2 + S D (lam fixed by S = lam q)
    rot = quad_coeffs(lambda S, D: S * (S + D) - S**2 / 2)
    tot = tuple(g + r for g, r in zip(grav, rot))
    P(f"    lam={lam}: gravity (S^2, SD, D^2) = {grav}; rotors = {rot}; total = {tot}")
P("    -> net quadratic = -D^2/2 = -(1-lam)^2 q^2/2 = -|q - X|^2/2 ; the S.D term is -1 in gravity and +1 in the rotors")

# (4) mutual interaction energies from the action
P("(4) mutual (bilinear) coefficient between two charge distributions A and B, quadratic order")
for lam in (0.0, 0.3, 0.7, 1.0):
    # same label at activity lam: e = -(qA+qB)^2/2 + lam(2-lam)(qA+qB)^2/2 (linear support) -> mutual coefficient
    same = -1 + lam * (2 - lam)
    # different labels: host (label k, activity lam) and dust (label s, lam_s = 0): rotors read q_k only
    diff = -1.0
    P(f"    lam={lam}: same label {same:+.4f} (= -(1-lam)^2 = {-(1-lam)**2:+.4f}) ; host vs dust of other label {diff:+.4f}")
# nonlinear check of 'different labels' at finite field: mixed second derivative of e(qk, qd)
lam = 0.6
e2 = lambda qk, qd: -(0.3 + qk + qd)**2 / 2 + U_lam(lam * qk, lam)
h = 1e-4; qk, qd = 0.2, 0.1
mixed = (e2(qk + h, qd + h) - e2(qk + h, qd - h) - e2(qk - h, qd + h) + e2(qk - h, qd - h)) / (4 * h * h)
P(f"    finite field (lam=0.6, q_k=0.2, q_d=0.1, g_b=0.3): d2e/dq_k dq_d = {mixed:+.6f} (Newton: -1)")

# (5) the protocol's L2 formula vs a genuine two-label mixture
P("(5) L2 of the protocol: quadratic part -(q^2/2)[1 + lam(1-lam)] on top of lam U1(q)")
for f in (0.3, 0.6, 0.9):
    q = 1e-3
    L2 = f * U1(q) - (1 + f * (1 - f)) * q**2 / 2
    mix = -(q)**2 / 2 + U1(f * q)       # supported label (lam=1) with field f q + dust of another label (1-f) q
    act = U_lam(f * q, f) - q**2 / 2     # action: one label at activity f
    P(f"    f={f}: 2E/q^2: L2 {2*L2/q**2:+.5f}, two-label mixture {2*mix/q**2:+.5f}, action (activity) {2*act/q**2:+.5f}")
P("    -> L2 = energy of a two-label mixture (supported fraction f at lam=1 + dust of another label), not of activity f.")
P("       mixture - activity = -f(1-f) q^2 - ... : the difference is exactly the S.D term (2 f(1-f) q^2/2).")

# (6) thresholds with pairing coefficient Bq (article: E = Pi0 lam/(1+lam) + lam*Delta' - Bq lam^2 form)
P("(6) selection with E(lam) = Pi0 lam/(1+lam) + lam (P - S) + s*Bq*lam(1-lam)   [s=+1 action, s=-1 counterfactual L2]")
def thresholds(Pi0, Bq, s):
    # in terms of h = S - P (gain minus charge cost, U1 part)
    birth = Pi0 + s * Bq            # E'(0) < 0
    coex = Pi0 / 2                  # E(1) = E(0): pairing vanishes at both poles
    ret = Pi0 / 4 - s * Bq          # E'(1) > 0 lost
    return birth, coex, ret
for s in (+1, -1):
    for Bq in (0.0, 0.1, 0.3, 0.5, 1.0, 5.0):
        b, c, r = thresholds(1.0, Bq, s)
        quart = -(1.0 + s * Bq)     # beta/2 at birth (coefficient of lam^2)
        P(f"    s={s:+d}, Bq/Pi0={Bq:4.1f}: birth {b:+.3f}, coex {c:+.3f}, return {r:+.3f}; geometric-mean test "
          f"{np.sqrt(abs(b*r))/c if b*r>0 else float('nan'):.4f}; hysteresis width {b-r:+.3f}; beta/2 = {quart:+.3f}")
# crossover field where Bq = Pi0 (D of 1216)
G_SI = 6.674e-11; D_SI = 3.45105e-15; a0 = 1.132e-10
q_x = np.sqrt(8 * np.pi * G_SI * D_SI)
P(f"    Bq = Pi0 at q = sqrt(8 pi G Pi0) = {q_x:.3e} m/s^2 = {q_x/a0:.4f} a0 ; Bq = 3 Pi0/8 at q = {np.sqrt(3/8)*q_x/a0:.4f} a0")
# isothermal halo: (P + Bq)/S at quadratic order = V^2/sigma*^2  (dwarf sorting)
for Vc in (16.5, 30.0, 200.0, 350.0):
    P(f"    isothermal halo V={Vc:5.1f} km/s: (U1/4piG + Bq)/(sigma*^2 rho) ~ V^2/sigma*^2 = {(Vc/248)**2:.4f}")

open(__file__.replace('.py', '_out.txt'), 'w').write("\n".join(out) + "\n")
print("\n".join(out))
