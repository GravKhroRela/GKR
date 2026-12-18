"""Q5 (and structural part of Q3): rotor representation identities.
Checks:
 (1) uniform average of e_Delta over Delta in [0,1/3] equals y^2/2 + G_2L(y)
 (2) closed form U1(p) equals 2B^2 (y d + G(y)) - p^2/2 at y = d/sqrt(1-6d), and that
     this y is the stationary point (maximum) of y d + G(y)  (Legendre structure)
 (3) exact power series of U1 (rational arithmetic): coefficients 1/2, 1/3, 3/16, ...
 (4) U1(a0) = 13 a0^2/6 ; V'(p) = 2p[(1-p/a0)^(-1/2) - 1]
 (5) identity U_lambda(lambda q) = lambda U1(q) + lambda(1-lambda) q^2/2 with
     U_lambda(p) + p^2/2 = 2B^2 max_y [y d + lambda G(y)]
 (6) four-state Clifford Hamiltonian ground energy = e_Delta (and degeneracy)
 (7) tangency: e_Delta ~ y^4/(8 Delta^2); F has no y^2 term
"""
import numpy as np
from fractions import Fraction as Fr
from scipy.integrate import quad
from scipy.optimize import minimize_scalar, brentq

a0 = 1.0
B = 6 * a0

def G2L(y):
    return y**3 - np.expm1(1.5*np.log1p(9*y*y)) / 27   # stable at small y

def e_layer(y, D, eps=0.0):
    return 0.5 * (np.sqrt((D+eps)**2 + y*y) - D)**2

def U1_closed(p):
    s = np.sqrt(1 - p/a0)
    return p*p*(4*(2+s)/(3*(1+s)**2) - 0.5)

def U_lambda_legendre(p, lam=1.0):
    d = p / B
    # maximize y d + lam G(y) over y >= 0
    f = lambda y: -(y*d + lam*G2L(y))
    # stationary: lam G'(y) = -d ; G' = 3y^2 - y sqrt(1+9y^2)
    gp = lambda y: -lam*y/(3*y + np.sqrt(1+9*y*y)) + d   # stable form of lam*G'(y) + d
    # G' is decreasing from 0 to -1/6 as y->inf ; root exists iff d/lam < 1/6
    ys = brentq(gp, 1e-300, 1e8, xtol=1e-300, rtol=1e-15, maxiter=2000) if d > 0 else 0.0
    return 2*B*B*(ys*d + lam*G2L(ys)) - p*p/2, ys

out = []
P = out.append

# (1)
P("(1) uniform average of e_Delta over [0,1/3] vs y^2/2 + G_2L")
for y in [1e-3, 1e-2, 0.1, 0.5, 1.0, 3.0]:
    avg = 3*quad(lambda D: e_layer(y, D), 0, 1/3, epsabs=1e-15, epsrel=1e-13)[0]
    ref = y*y/2 + G2L(y)
    P(f"  y={y:8.3g}  avg={avg:.15e}  ref={ref:.15e}  rel.diff={(avg-ref)/ref:.2e}")

# (2)
P("\n(2) closed form U1 vs Legendre 2B^2 max_y[y d + G(y)] - p^2/2, and y* = d/sqrt(1-6d)")
for p in [1e-4, 1e-2, 0.1, 0.5, 0.9, 0.999]:
    UL, ys = U_lambda_legendre(p)
    d = p/B
    yform = d/np.sqrt(1-6*d)
    # second derivative of y d + G at y*: G''(y*) <0 => maximum
    Sy = np.sqrt(1+9*ys*ys)
    G2 = -1/(Sy*(3*ys+Sy)**2)   # exact G''(y*)
    P(f"  p={p:7.4g}  U1_closed={U1_closed(p):.12e}  Legendre={UL:.12e}  "
      f"y*={ys:.10e}  d/sqrt(1-6d)={yform:.10e}  G''(y*)={G2:.4f}")
# concavity of G globally (-> Legendre-Fenchel well defined)
yy = np.linspace(1e-4, 50, 200001)
# exact: G'(y) = -y/(3y+S), S = sqrt(1+9y^2)  =>  G''(y) = -1/(S (3y+S)^2) < 0 for all y
S = np.sqrt(1+9*yy*yy)
G2 = -1/(S*(3*yy+S)**2)
G2num = np.gradient(np.gradient(G2L(yy[:2000]), yy[:2000]), yy[:2000])
P(f"  G''(y) = -1/(S(3y+S)^2): max on (0,50] = {G2.max():.3e} (<0 => G strictly concave, y* unique maximum);"
  f" check vs numerical on small y: max|diff|={np.abs(G2num[5:-5]-G2[:2000][5:-5]).max():.1e}")
P(f"  G'(y) range: G'(0)=0, G'(50)={-50/(150+np.sqrt(1+9*2500)):.6f} -> -1/6 as y->inf, so d<1/6 i.e. p<a0")

# (3) exact series with Fractions: u = p/a0, s = sqrt(1-u)
N = 8
def series_sqrt_one_minus(N):
    # sqrt(1-u) = sum binom(1/2,k)(-u)^k
    c = [Fr(1)]
    b = Fr(1)
    for k in range(1, N):
        b = b*(Fr(1, 2) - (k-1))/k
        c.append(b*(-1)**k)
    return c
def mul(a, b):
    r = [Fr(0)]*N
    for i in range(N):
        for j in range(N-i):
            r[i+j] += a[i]*b[j]
    return r
def inv(a):
    r = [Fr(0)]*N
    r[0] = 1/a[0]
    for n in range(1, N):
        r[n] = -sum(a[k]*r[n-k] for k in range(1, n+1))/a[0]
    return r
s = series_sqrt_one_minus(N)
two_plus_s = [s[0]+2] + s[1:]
one_plus_s = [s[0]+1] + s[1:]
br = mul([Fr(4, 3)*c for c in two_plus_s], inv(mul(one_plus_s, one_plus_s)))
br[0] -= Fr(1, 2)
P("\n(3) exact series U1(p) = p^2 * sum c_k (p/a0)^k :")
P("  " + ", ".join(f"c{k}={br[k]}" for k in range(6)))
# V'(p) series check: V = U1 - p^2/2 ; V' = 2p[(1-u)^(-1/2)-1]
# coefficient of p^(k+2) in V is br[k] (k>=1); V' coefficient of p^(k+1): (k+2)br[k]
# 2p[(1-u)^(-1/2)-1] = 2 sum_{k>=1} binom(2k,k)/4^k u^k p
from math import comb
ok = all((k+2)*br[k] == 2*Fr(comb(2*k, k), 4**k) for k in range(1, N-1))
P(f"  V'(p) = 2p[(1-p/a0)^(-1/2)-1] matches derivative of closed form, term by term to order {N-2}: {ok}")

# (4)
P(f"\n(4) U1(a0) = {U1_closed(1.0):.15f} ; 13/6 = {13/6:.15f}")
for p in [0.01, 0.3, 0.8]:
    h = 1e-6
    num = (U1_closed(p+h) - U1_closed(p-h))/(2*h) - p
    P(f"  p={p}: numerical V'={num:.10e}  formula={2*p*((1-p)**-0.5-1):.10e}")

# (5)
P("\n(5) U_lambda(lambda q) = lambda U1(q) + lambda(1-lambda) q^2/2")
for lam in [1.0, 0.9, 0.5]:
    for q in [0.01, 0.3, 0.8]:
        lhs, _ = U_lambda_legendre(lam*q, lam)
        rhs = lam*U1_closed(q) + lam*(1-lam)*q*q/2
        P(f"  lam={lam} q={q}: lhs={lhs:.12e} rhs={rhs:.12e} diff={lhs-rhs:.1e}")

# (6) Clifford four-state realisation
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
I2 = np.eye(2)
Gam = [np.kron(sx, sx), np.kron(sx, sy), np.kron(sx, sz), np.kron(sy, I2), np.kron(sz, I2)]
ac = max(np.abs(Gam[i]@Gam[j] + Gam[j]@Gam[i] - 2*(i == j)*np.eye(4)).max() for i in range(5) for j in range(5))
P(f"\n(6) Clifford: max |{{G_i,G_j}} - 2 delta_ij| = {ac:.1e}")
rng = np.random.default_rng(1)
for _ in range(4):
    yv = rng.normal(size=3)*rng.uniform(0.01, 2); D = rng.uniform(0, 1/3)
    y = np.linalg.norm(yv)
    M = sum(yv[i]*Gam[i] for i in range(3)) + D*Gam[3]
    H = 0.5*(y*y + 2*D*D)*np.eye(4) + D*M
    ev = np.linalg.eigvalsh(H)
    P(f"  y={y:.4f} D={D:.4f}: eigenvalues={np.round(ev, 10)}  e_D(y)={0.5*(np.sqrt(D*D+y*y)-D)**2:.10f}")
P("  H = (1/2)(M + D)^2 with M^2=(y^2+D^2): ground = (1/2)(sqrt(y^2+D^2)-D)^2, doubly degenerate")
# decentred version: mass term m != D in M
D, m, y = 0.2, 0.21, 0.05
M = y*Gam[0] + m*Gam[3]
H = 0.5*(M + D*np.eye(4))@(M + D*np.eye(4))
P(f"  decentred (m={m}, D={D}, y={y}): ground={np.linalg.eigvalsh(H)[0]:.10f}  "
  f"(1/2)(sqrt(y^2+m^2)-D)^2={0.5*(np.sqrt(y*y+m*m)-D)**2:.10f}")

# (7) tangency
P("\n(7) tangency: e_Delta(y)/(y^4/(8 Delta^2)) for Delta=0.1")
for y in [1e-3, 1e-2, 3e-2]:
    P(f"  y={y}: ratio={e_layer(y, 0.1)/(y**4/(8*0.01)):.6f}")
for y in [1e-4, 1e-3, 1e-2]:
    F = y*y/2 + G2L(y)
    P(f"  F(y)/y^3 at y={y}: {F/y**3:.6f}   (-> 1 : no y^2 term, F = y^3 + O(y^4))")

open('/home/claude/gkr/dossier_1200/V/q5_rotor_identities_output.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
