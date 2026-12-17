"""Q1-Q3 of dossier 1194: numerical checks of the reduced-model algebra.

Reduced density (units a0), from the note p.2:
  E = 72[F_A(y) - F_A(0) + (z-y)^2/2 - n z/12 + c q y/12],  g = 6 z,  n = b + q
  F_A(y) = y^2/2 + 1/27 - (A/9) * I(y),  I(y) = int_0^1 t sqrt(t^2+9y^2) dt
         = [(1+9y^2)^{3/2} - |3y|^3]/3
Everything here is checked by brute-force minimisation against closed forms.
"""
import numpy as np
from scipy.optimize import minimize, brentq

rng = np.random.default_rng(1194)


def I(y):
    return ((1 + 9 * y * y) ** 1.5 - abs(3 * y) ** 3) / 3.0


def F(A, y):
    return y * y / 2 + 1 / 27 - A / 9 * I(y)


def E(v, A, b, q, c):
    y, z = v
    n = b + q
    return 72 * (F(A, y) - F(A, 0) + (z - y) ** 2 / 2 - n * z / 12 + c * q * y / 12)


def d(a):
    return np.sqrt(1 + a * a) - a


def n_of_a(A, a):
    return 4 * a * (1 - A * d(a))


def a_of_n(A, n):
    # n(a) is odd in a (F_A depends on |y|)
    if n == 0:
        return 0.0
    s = np.sign(n)
    return s * brentq(lambda a: n_of_a(A, a) - abs(n), 0, abs(n) + 10)


def G(A, n):
    return 2 * a_of_n(A, n) + n / 2


def pstar(b):
    # law: 2p[(1-p)^(-1/2) - 1] = b, 0 <= p < 1
    if b <= 0:
        return 0.0
    return brentq(lambda p: 2 * p * ((1 - p) ** -0.5 - 1) - b, 0, 1 - 1e-15)


def g_closed(A, b, q, c):
    # derived: a = a_A(b + (1-c) q), g = 2a + n/2
    a = a_of_n(A, b + (1 - c) * q)
    return 2 * a + (b + q) / 2


def brute(A, b, q, c):
    n = b + q
    best = None
    for y0 in [n / 12, n / 6, 0.5, 2.0]:
        r = minimize(E, [y0, y0 + n / 12], args=(A, b, q, c), method="Nelder-Mead",
                     options=dict(xatol=1e-12, fatol=1e-14, maxiter=40000))
        if best is None or r.fun < best.fun:
            best = r
    return 6 * best.x[1], best.fun


out = []
P = out.append

# ---------- Q1: A = 0, c = 0 -> g = n ----------
P("Q1. A=0, c=0: brute-force g vs n")
mx = 0
for _ in range(30):
    b, q = 10 ** rng.uniform(-3, 2, 2)
    g, _e = brute(0.0, b, q, 0.0)
    mx = max(mx, abs(g / (b + q) - 1))
P(f"  max |g/n - 1| over 30 random (b,q) in [1e-3,1e2]: {mx:.2e}")
P("  split at A=0: direct 6*(n/12) = n/2, relay 6y = 2a = n/2 (closed form)")

# G_A limits
P("Q1. G_A(n): A=0 -> n ; A=1 -> g*(n) = n + p*(n)")
mx = 0
for n in np.logspace(-4, 4, 41):
    mx = max(mx, abs(G(1.0, n) / (n + pstar(n)) - 1))
P(f"  max |G_1(n)/(n+p*(n)) - 1| on n in [1e-4,1e4]: {mx:.2e}")
for n in [1e-6, 1e-4, 1e-2]:
    P(f"  weak field n={n:g}: G_1/sqrt(n) = {G(1, n)/np.sqrt(n):.6f}")
for n in [1e2, 1e4, 1e6]:
    P(f"  strong field n={n:g}: G_1 - n = {G(1, n)-n:.6f}  (-> 1, i.e. +a0)")
for A in [0.25, 0.5, 0.75, 0.9]:
    kap = (2 - A) / (2 * (1 - A))
    P(f"  A={A}: G_A(n)/n at n=1e-6: {G(A,1e-6)/1e-6:.5f} vs (2-A)/(2(1-A)) = {kap:.5f};"
      f" G_A(n)-n at n=1e4: {G(A,1e4)-1e4:.5f} (-> A)")

# ---------- Q2: coupling ----------
P("\nQ2. coupling c: brute-force vs closed form g = G_A(b+(1-c)q) - (b+(1-c)q)/2 + n/2")
mx = 0
for _ in range(40):
    A = rng.uniform(0, 1)
    c = rng.uniform(0, 1.2)
    b, q = 10 ** rng.uniform(-2, 1.5, 2)
    g, _e = brute(A, b, q, c)
    mx = max(mx, abs(g / g_closed(A, b, q, c) - 1))
P(f"  max rel. deviation over 40 random (A,c,b,q): {mx:.2e}")
mx = 0
for _ in range(40):
    A = rng.uniform(0, 1)
    b, q = 10 ** rng.uniform(-2, 1.5, 2)
    g, _e = brute(A, b, q, 1.0)
    mx = max(mx, abs(g - (G(A, b) - b / 2 + (b + q) / 2)))
P(f"  c=1: max |g - [G_A(b) - b/2 + n/2]| = {mx:.2e}")
P("  c=1, A=0: g = b + q/2 ; general c, A=0: g = b + (1 - c/2) q")
for c in [0, 0.5, 1]:
    b, q = 0.3, 2.0
    g, _e = brute(0.0, b, q, c)
    P(f"    c={c}: brute g={g:.6f}  b+(1-c/2)q={b+(1-c/2)*q:.6f}")

# energy derivatives (envelope): dE/db = -g, dE/dq = -(g - c*6y) ...
P("  Conjugates at the minimum (finite differences), c=1:")
for (A, b, q) in [(0.0, 0.3, 2.0), (0.6, 0.3, 2.0), (1.0, 0.3, 2.0)]:
    h = 1e-5
    def Em(bb, qq):
        return brute(A, bb, qq, 1.0)[1]
    dEdb = (Em(b + h, q) - Em(b - h, q)) / (2 * h)
    dEdq = (Em(b, q + h) - Em(b, q - h)) / (2 * h)
    g = brute(A, b, q, 1.0)[0]
    P(f"    A={A}: g={g:.5f}  -dE/db={-dEdb:.5f}  -dE/dq={-dEdq:.5f}  n/2={(b+q)/2:.5f}")

# ---------- Q3: sweep in A, A_req, energy in A ----------
P("\nQ3. c=1: g(A) = G_A(b) + q/2 is increasing in A, from b+q/2 (A=0) to g*(b)+q/2 (A=1)")
ok = True
for b in [1e-3, 0.1, 1, 10]:
    gs = [G(A, b) for A in np.linspace(0, 1, 101)]
    ok &= np.all(np.diff(gs) > 0)
    P(f"  b={b:g}: G_0={gs[0]:.6g} (b={b:g}), G_1={gs[-1]:.6g} (g*={b+pstar(b):.6g}); strictly increasing: {np.all(np.diff(gs)>0)}")


def Areq(b, q):
    p = pstar(b)
    a = (b + 2 * p - q) / 4
    if a <= b / 4:
        return 0.0
    return (1 - b / (4 * a)) / d(a)


P("  A_req(b,q) = [1 - b/(4a)]/(sqrt(1+a^2)-a), a = (b + 2p* - q)/4 ; clip to 0 when q >= 2p*")
mx = 0
for _ in range(200):
    b = 10 ** rng.uniform(-3, 2)
    q = rng.uniform(0, 3) * pstar(b)
    A = Areq(b, q)
    g_rule = b + max(pstar(b), q / 2)
    g_mod = G(A, b) + q / 2
    mx = max(mx, abs(g_mod / g_rule - 1))
    assert 0 <= A <= 1 + 1e-12
P(f"  max |g(A_req)/g_rule - 1| over 200 draws: {mx:.2e} ; A_req always in [0,1]")

P("  Energy at fixed (b,q) as a function of A (c=1): E_min(A) and dE/dA")
for (b, q) in [(0.3, 0.1), (0.3, 2.0)]:
    row = []
    for A in [0, 0.25, 0.5, 0.75, 1.0]:
        row.append(brute(A, b, q, 1.0)[1])
    P(f"    b={b}, q={q}: E_min(A=0..1) = " + ", ".join(f"{e:.6f}" for e in row))
P("  dE/dA (envelope) = -8[I(y_A(b)) - I(0)] < 0, independent of q:")
for b in [0.3]:
    for q in [0.1, 2.0]:
        h = 1e-4
        A = 0.5
        dEdA = (brute(A + h, b, q, 1)[1] - brute(A - h, b, q, 1)[1]) / (2 * h)
        y = a_of_n(A, b) / 3
        P(f"    b={b}, q={q}: FD dE/dA={dEdA:.6f}  -8[I(y)-I(0)]={-8*(I(y)-I(0)):.6f}")

with open("/home/claude/gkr/dossier_1194/V/q123_out.txt", "w") as f:
    f.write("\n".join(out) + "\n")
print("\n".join(out))
