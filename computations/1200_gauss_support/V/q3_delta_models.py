"""Q3: delta = error on the coefficient of q^2/2.  Units a0 = 1, B = 6.
(i)  author's table: y = delta x + 2x[(1-x)^(-1/2)-1], ratio g/g_law
(ii) eta, lambda: energy  lam*U1(eta q) + lam(1-lam) eta^2 q^2/2 - q^2/2 - g_b q
     -> g_b = c1 q + c2 q^2 + ... with c1 = lam(2-lam)eta^2 - 1 (= delta), c2 = lam eta^3 (a0 -> a0/c2)
(iii) decentred spheres (gap eps): F_eps(y) = 3 int_0^{1/3} (1/2)(sqrt(y^2+(D+eps)^2)-D)^2 dD - const
     exact parametric equilibrium (lam = eta = 1):  g_b = 2B F'(y),  q = B(y - F'(y)),  g = B(y + F'(y))
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
out = []; P = out.append
B = 6.0

def Vp(x):  # V'(q)/a0 as function of x = q/a0
    return 2*x*((1-x)**-0.5 - 1)

def q_law(yb, delta=0.0, c2=1.0):
    """solve yb = delta x + c2-rescaled V'  (c2 rescales a0: V' evaluated at x*c2... keep simple: c2=1)"""
    f = lambda x: delta*x + Vp(x) - yb
    lo = max(0.0, -delta) * 0.5 if delta < 0 else 0.0
    # for delta<0, f<0 on (0, x*) ; root is above x* where delta x + V'(x) = 0
    xs = 1e-300
    if delta < 0:
        xs = brentq(lambda x: delta + Vp(x)/x, 1e-15, 1-1e-15)
    return brentq(f, xs, 1-1e-16)

P("(i) Author's table check: g/g_law with g = g_b + q")
for yb in [1e-2, 1e-4, 1e-6]:
    g0 = yb + q_law(yb)
    r = [(yb + q_law(yb, d))/g0 for d in (-0.01, 0.01)]
    P(f"  g_b={yb:.0e} a0 : delta=-1% -> {r[0]:.3f} ; delta=+1% -> {r[1]:.3f}")
P("  small-field expansion: q = (a0/2)[-delta + sqrt(delta^2 + 4 g_b/a0)];  q/q_law -> 1 - delta/(2 sqrt(g_b/a0))")
P("  delta<0: zero-baryon equilibrium has q = |delta| a0 (+O(delta^2)) : spontaneous field, unbounded mass M_c(r) ~ |delta| a0 r^2/G")

P("\n(ii) eta, lambda:  delta = lam(2-lam) eta^2 - 1  ;  a0_eff = a0/(lam eta^3)")
for eta in [0.97, 0.99, 1.0, 1.01, 1.03]:
    P(f"  lam=1, eta={eta}: delta = eta^2-1 = {eta**2-1:+.4f}")
for lam in [0.99, 0.95, 0.9, 0.8, 0.5]:
    P(f"  eta=1, lam={lam}: delta = -(1-lam)^2 = {-(1-lam)**2:+.5f} ; a0_eff/a0 = {1/lam:.4f}")
P("  delta = 0 manifold: eta^2 = 1/(lam(2-lam)) ; e.g. lam=0.9 -> eta = %.5f" % (1/np.sqrt(0.9*1.1)))
# numerical check of the expansion with exact U1
def U1(p):
    s = np.sqrt(1-p); return p*p*(4*(2+s)/(3*(1+s)**2) - 0.5)
for lam, eta in [(0.9, 1.0), (1.0, 1.02), (0.9, 1/np.sqrt(0.99))]:
    E = lambda q, yb: lam*U1(eta*q) + lam*(1-lam)*eta**2*q*q/2 - q*q/2 - yb*q
    h = 1e-7; q = 1e-4
    dE = lambda q: (E(q+h, 0) - E(q-h, 0))/(2*h)   # = g_b(q)
    c1num = (dE(2e-4) * 1e-4**2 - dE(1e-4) * 2e-4**2) / (2e-4*1e-4**2 - 1e-4*2e-4**2)
    P(f"  numerical: lam={lam}, eta={eta:.5f}: c1={c1num:+.6f}  formula={lam*(2-lam)*eta**2-1:+.6f}")

P("\n(iii) decentred spheres (gap eps between sphere and zero-field point)")
def Fp(y, eps):
    """F'_eps(y) = 3 y int_0^{1/3} (sqrt(y^2+(D+eps)^2)-D) / sqrt(y^2+(D+eps)^2) dD
    integrated piecewise around the sharp features (width ~ |eps| near D=0, width ~ y near D=-eps)"""
    f = lambda D: (np.sqrt(y*y+(D+eps)**2) - D)/np.sqrt(y*y+(D+eps)**2)
    br = {0.0, 1/3}
    for c in ([abs(eps)] + ([-eps] if eps < 0 else [])):
        for k in [0, 1e-3, 1e-2, 0.1, 1, 10, 100, 1e3]:
            for sgn in (-1, 1):
                for w in (abs(eps), y):
                    v = c + sgn*k*w
                    if 0 < v < 1/3: br.add(v)
    br = sorted(br)
    tot = 0.0
    for a, b in zip(br[:-1], br[1:]):
        tot += quad(f, a, b, limit=200, epsabs=0, epsrel=1e-11)[0]
    return 3*y*tot
def solve_eps(yb, eps):
    """find y with 2B F'(y) = yb (largest-branch root for eps<0), return g/a0"""
    ys = np.logspace(-9, 0.5, 600)
    vals = np.array([2*B*Fp(y, eps) - yb for y in ys])
    idx = np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]
    if len(idx) == 0:
        return np.nan, np.nan
    i = idx[-1]
    y = brentq(lambda y: 2*B*Fp(y, eps) - yb, ys[i], ys[i+1], xtol=1e-18)
    return B*(y + Fp(y, eps)), B*(y - Fp(y, eps))
# sanity eps=0 vs closed law
for yb in [1e-2, 1e-4]:
    g, q = solve_eps(yb, 0.0)
    P(f"  check eps=0, g_b={yb:.0e}: g={g:.10e}  law={yb+q_law(yb):.10e}")
P("  eps>0: c_F = F''(0) = 3 eps ln(1+1/(3eps)) ; delta_eff = 2c_F/(1-c_F)")
P("   eps        c_F(formula)  c_F(num)    delta_eff   g/g_law at g_b = 1e-1, 1e-2, 1e-3, 1e-4 a0")
for eps in [1e-5, 1e-4, 3e-4, 1e-3, 1e-2]:
    cF = 3*eps*np.log1p(1/(3*eps))
    cnum = Fp(1e-9*eps, eps)/(1e-9*eps)
    rr = []
    for yb in [1e-1, 1e-2, 1e-3, 1e-4]:
        g, _ = solve_eps(yb, eps); rr.append(g/(yb + q_law(yb)))
    P(f"  {eps:8.0e}   {cF:.6e}  {cnum:.6e}  {2*cF/(1-cF):+.5f}    " + "  ".join(f"{r:.4f}" for r in rr))
P("  eps<0 (sphere encloses the zero-field point for D>|eps|): F has a negative y^2 (log-divergent) part")
P("   eps       zero-baryon spontaneous field q0/a0     g/g_law at g_b = 1e-1, 1e-2, 1e-3, 1e-4 a0")
for eps in [-1e-5, -1e-4, -3e-4, -1e-3]:
    # spontaneous: largest y with F'(y)=0
    ys = np.logspace(-10, -1, 800); v = np.array([Fp(y, eps) for y in ys])
    idx = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]
    q0 = np.nan
    if len(idx):
        i = idx[-1]; y0 = brentq(lambda y: Fp(y, eps), ys[i], ys[i+1], xtol=1e-20); q0 = B*y0
    rr = []
    for yb in [1e-1, 1e-2, 1e-3, 1e-4]:
        g, _ = solve_eps(yb, eps); rr.append(g/(yb + q_law(yb)))
    P(f"  {eps:9.0e}   {q0:.4e}                          " + "  ".join(f"{r:.4f}" for r in rr))

open('/home/claude/gkr/dossier_1200/V/q3_delta_models_output.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
