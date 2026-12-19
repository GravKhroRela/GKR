"""Q2 - can the rotor vacuum be the chiral condensate?

(A) a rotor layer is an O(4) chiral circle: M = y.Gamma + Delta Gamma4 = [[0, A^+], [A, 0]], A = Delta - i y.tau
(B) density of states: N = 3 xi (v27, 2+1-like Dirac point) vs N = 18 xi^2 (3+1 Dirac cone of trios moving in space)
(C) a chiral gap M_c in the same fermions: E = sqrt(xi^2 + M_c^2 + y^2) -> the deep law is lost for y < M_c
(D) Sp(4) pseudo-reality of rotors and trios (Pauli-Gursey premise); Spin(4) content of the 20 and of Lambda^3(4)
(E) the clock breaks the rotor Spin(4) at the layer scale: what pion mass would that give
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from itertools import product
from scipy.integrate import quad
from scipy.optimize import brentq
from lib1242 import *

out = []
P = out.append
rng = np.random.default_rng(1242)

# ---------------- (A) ----------------
s0 = np.eye(2); s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1]).astype(complex)
tau = [s1, s2, s3]
Z = np.zeros((2, 2))
Gam = [np.block([[Z, 1j * t], [-1j * t, Z]]) for t in tau]
Gam.append(np.block([[Z, s0], [s0, Z]]).astype(complex))           # Gamma4
G5 = np.block([[s0, Z], [Z, -s0]]).astype(complex)                   # chirality
Gam5 = Gam + [G5]
err = max(np.abs(Gam5[a] @ Gam5[b] + Gam5[b] @ Gam5[a] - 2 * (a == b) * np.eye(4)).max() for a in range(5) for b in range(5))
P("(A) Clifford check (5 anticommuting Gammas, chiral basis): max error = %.1e" % err)
emax = 0; smax = 0
for _ in range(200):
    y = rng.normal(size=3); D = rng.uniform(0, 1 / 3)
    Mm = sum(y[i] * Gam[i] for i in range(3)) + D * Gam[3]
    A = D * s0 - 1j * sum(y[i] * tau[i] for i in range(3))
    emax = max(emax, np.abs(Mm[2:, :2] - A).max(), np.abs(Mm[:2, 2:] - A.conj().T).max())
    ev = np.linalg.eigvalsh(Mm)
    smax = max(smax, np.abs(np.sort(np.abs(ev)) - np.sqrt(D * D + y @ y)).max())
P(f"   M = y.Gamma + Delta Gamma4 has lower block A = Delta - i y.tau (sigma-model form, sigma = Delta, pi = -y): max error {emax:.1e}")
P(f"   spectrum +-sqrt(Delta^2 + y^2) (fermion of 'constituent mass' |Sigma| = |(Delta, y)|): max error {smax:.1e}")
# L x R invariance: A -> uR A uL^+ leaves det, spectrum invariant ; clock term picks sigma direction
P("   Layer energy on S^3(Delta): E = const - (y, Delta).S  -> O(4) vector S in an external field h = (y, Delta):")
P("   sigma-direction explicit breaking h_sigma = Delta (the clock) and a 'pion source' y (the field).")
D = 0.2
H0 = 0.5 * (2 * D**2) * np.eye(4) + D * (D * Gam[3])
P(f"   tilt (pion-like) gap at y = 0, Delta = {D}: spectrum {np.round(np.linalg.eigvalsh(H0), 6)} -> 2 Delta^2 = {2*D*D:.3f}")
P("   in sigma-model terms m_tilt^2 f^2 = h f with h = f = Delta: no hierarchy (m_tilt ~ f): the tilt quanta are NOT light pseudo-Goldstones [D]")


# ---------------- (B) DOS ----------------
def _piecewise(fun, cut, scale):
    """integrate on [0, cut] with log-spaced breakpoints around the small scale"""
    edges = [0.0] + list(np.geomspace(max(scale, 1e-14) * 1e-3, cut, 60))
    edges = sorted(set([e for e in edges if e <= cut] + [cut]))
    return sum(quad(fun, a, b, limit=200, epsabs=0, epsrel=1e-12)[0] for a, b in zip(edges[:-1], edges[1:]))


def K_of_y(y, Nfun, cut=1 / 3, Mc=0.0, lam=None):
    """K(y) = 1 - lam_c int N/sqrt(xi^2+Mc^2+y^2) with lam_c = 1/int N/sqrt(xi^2+Mc^2) (criticality retuned),
    written without cancellation: K = lam_c y^2 int N/(a b (a+b)), a = sqrt(xi^2+Mc^2), b = sqrt(a^2+y^2)"""
    if lam is None:
        lam = 1 / _piecewise(lambda x: Nfun(x) / np.sqrt(x * x + Mc * Mc), cut, max(Mc, 1e-14)) if Mc > 0 else 1.0
    def fun(x):
        a = np.sqrt(x * x + Mc * Mc); b = np.sqrt(a * a + y * y)
        return Nfun(x) / (max(a, 1e-300) * b * (a + b))
    return lam * y * y * _piecewise(fun, cut, min(y, Mc) if Mc > 0 else y)


def F_of_y(y, Nfun, cut=1 / 3):
    """F = y^2/2 + int N (xi - s), s = sqrt(xi^2+y^2), at lambda = 1, without cancellation:
    F = (y^4/2) int (N(xi)/xi) / (xi+s)^2"""
    return 0.5 * y**4 * _piecewise(lambda x: (Nfun(x) / x if x > 0 else 0.0) / (x + np.sqrt(x * x + y * y)) ** 2, cut, y)


N2 = lambda x: 3 * x
N3 = lambda x: 18 * x * x
P("\n(B) Critical point lambda = 1 with two densities of states, both normalised to int N/xi = 1 on [0, 1/3]:")
P(f"   checks: int 3xi/xi = {quad(lambda x: N2(x)/x, 0, 1/3)[0]:.6f} ; int 18xi^2/xi = {quad(lambda x: N3(x)/x, 0, 1/3)[0]:.6f}")
P("     y        F(3xi)/y^3   F(18xi^2)/[(9/4)y^4(ln(2c/y)-1/4)]   slope dlnF/dlny (3xi, 18xi^2)   K(3xi)/(3y)   K(18xi^2)/[9y^2(ln(2c/y)-1/2)]")
ys = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
cc = 1 / 3
for y in ys:
    h = 1e-3
    F2, F3 = F_of_y(y, N2), F_of_y(y, N3)
    sl2 = (np.log(F_of_y(y * (1 + h), N2)) - np.log(F_of_y(y * (1 - h), N2))) / (np.log(1 + h) - np.log(1 - h))
    sl3 = (np.log(F_of_y(y * (1 + h), N3)) - np.log(F_of_y(y * (1 - h), N3))) / (np.log(1 + h) - np.log(1 - h))
    K2, K3 = K_of_y(y, N2), K_of_y(y, N3)
    P(f"   {y:.0e}   {F2/y**3:.6f}     {F3/(2.25*y**4*(np.log(2*cc/y)-0.25)):.6f}                       {sl2:.4f}, {sl3:.4f}               {K2/(3*y):.5f}     {K3/(9*y*y*(np.log(2*cc/y)-0.5)):.5f}")
P("   -> N = 3xi gives the y^3 term (deep law g ~ sqrt(a0 g_b)) ; a 3+1 Dirac cone gives y^4 ln y: g_b/2B ~ y^3 ln, g ~ g_b^(1/3) [D, N]")
P("      i.e. V^2 = g r ~ r^(1/3) at large r: no flat curves, no V^4 ~ M_b. Trios moving in 3D space cannot carry the law's channel.")

# ---------------- (C) chiral gap in the same fermions ----------------
P("\n(C) A chiral gap M_c in the layer spectrum, E = sqrt(xi^2 + M_c^2 + y^2), criticality retuned (lambda_c = 1/int N/sqrt(xi^2+M_c^2)):")
gb_min = 4e-5   # in units of a0, where v27 keeps 99 % of the deep supplement
src = gb_min / 12.0   # g_b/2B with B = 6 a0
ymin = brentq(lambda y: y * K_of_y(y, N2) - src, 1e-8, 0.1)
P(f"   reduced field at g_b = 4e-5 a0 (source g_b/2B = {src:.2e}): y_min = {ymin:.3e}")
for Mc in [0.0, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 1e-2]:
    lamc = 1 / _piecewise(lambda x: N2(x) / np.sqrt(x * x + Mc * Mc), 1 / 3, max(Mc, 1e-14)) if Mc > 0 else 1.0
    Kv = [K_of_y(y, N2, Mc=Mc, lam=lamc) for y in [ymin * 0.999, ymin * 1.001]]
    Km = 0.5 * sum(Kv)
    expo = (np.log(Kv[1]) - np.log(Kv[0])) / (np.log(1.001) - np.log(0.999))
    K0 = K_of_y(ymin, N2)
    P(f"   M_c = {Mc:.0e}: lambda_c - 1 = {lamc-1:.2e} ; K(y_min)/K_0(y_min) = {Km/K0:.4f} ; local exponent dlnK/dlny = {expo:.3f} (1 = deep law, 2 = lost)")
P("   -> the deep law at g_b = 4e-5 a0 survives to 1 % only if M_c < ~1e-5 (10 %: 1e-4), i.e. 3e-5 (3e-4) of the layer bandwidth 1/3 [D, N]")
eps_scale = (J_to_eV4(EPS_L)) ** 0.25
P(f"   if the layer bandwidth sits at the vacuum-energy scale eps_L^(1/4) = {eps_scale*1e3:.2f} meV, M_c < ~{3e-5*eps_scale*1e3:.1e} meV (1 %),")
P(f"   against M ~ 74-148 MeV required by Lyman-alpha (Q1): {74e6/(3e-5*eps_scale):.0e} too large [Ca, conditional on the energy scale]")

# ---------------- (D) pseudo-reality ----------------
P("\n(D) Sp(4) ~ Spin(5) pseudo-reality")
Sig = [(1j / 4) * (Gam5[a] @ Gam5[b] - Gam5[b] @ Gam5[a]) for a in range(5) for b in range(a + 1, 5)]
# find J with J Sig J^-1 = -Sig^*  : solve linear equations J Sig + Sig^* J = 0
rows = []
for S in Sig:
    rows.append(np.kron(np.eye(4), S.T) + np.kron(S.conj(), np.eye(4)))   # vec(J S) + vec(S* J), row-major vec
Mbig = np.vstack(rows)
u, sv, vh = np.linalg.svd(Mbig)
Jv = vh[-1].conj()
J = Jv.reshape(4, 4)
J = J / np.sqrt(np.abs(np.linalg.det(J))) ** 0.5
P(f"   null space dimension = {np.sum(sv < 1e-10)} ; ||J S + S* J|| max = {max(np.abs(J@S + S.conj()@J).max() for S in Sig):.1e}")
P(f"   J antisymmetric: ||J + J^T|| = {np.abs(J + J.T).max():.1e} ; J J^* = {np.round((J@J.conj())[0,0],6)} x 1  (-1 => pseudoreal)")
# trio space
J3 = np.kron(np.kron(J, J), J)
P(f"   trio (64): J3 = JxJxJ ; ||J3 + J3^T|| = {np.abs(J3 + J3.T).max():.1e} -> every trio irrep (20, 20', 4bar) is pseudoreal")
# symmetric subspace Sym^3(4)
basis = []
for idx in product(range(4), repeat=3):
    if idx[0] <= idx[1] <= idx[2]:
        v = np.zeros(64, complex)
        from itertools import permutations
        for p in set(permutations(idx)):
            v[p[0] * 16 + p[1] * 4 + p[2]] += 1
        basis.append(v / np.linalg.norm(v))
Bs = np.array(basis).T          # 64 x 20
Jsym = Bs.T @ J3 @ Bs            # bilinear form restricted (no conjugation: bilinear)
P(f"   Sym^3(4): dim {Bs.shape[1]} ; restricted invariant form antisymmetric: ||Js + Js^T|| = {np.abs(Jsym + Jsym.T).max():.1e}, rank {np.linalg.matrix_rank(Jsym)}")
P("   -> the unique Sp(4) singlet in 20 x 20 is ANTISYMMETRIC in the internal indices (the v27 'etat neutre unique'),")
P("      the Pauli-Gursey premise: a trio-trio 'diquark' can sit in one multiplet with trio-antitrio mesons [D for the algebra; I for the use]")
# Spin(4) content of the 20 and Lambda^3
eps = np.zeros((3, 3, 3))
for (i, j, k), s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
    eps[i, j, k] = s
Sab = lambda a, b: (1j / 4) * (Gam5[a] @ Gam5[b] - Gam5[b] @ Gam5[a])
JL = [-0.5 * (0.5 * sum(eps[i, j, k] * Sab(j, k) for j in range(3) for k in range(3)) + Sab(i, 3)) for i in range(3)]
JR = [-0.5 * (0.5 * sum(eps[i, j, k] * Sab(j, k) for j in range(3) for k in range(3)) - Sab(i, 3)) for i in range(3)]
cL = sum(x @ x for x in JL); cR = sum(x @ x for x in JR)
P(f"   single rotor: J_L^2 eigen {np.round(np.linalg.eigvalsh(cL),4)} ; J_R^2 {np.round(np.linalg.eigvalsh(cR),4)} -> 4 = (2,1)+(1,2) (a Euclidean Dirac spinor)")
I4 = np.eye(4)
def tot(Op):
    return np.kron(np.kron(Op, I4), I4) + np.kron(np.kron(I4, Op), I4) + np.kron(np.kron(I4, I4), Op)
TL = [tot(x) for x in JL]; TR = [tot(x) for x in JR]
CL = sum(x @ x for x in TL); CR = sum(x @ x for x in TR)
CLs = Bs.conj().T @ CL @ Bs; CRs = Bs.conj().T @ CR @ Bs
# simultaneous diagonalisation via a generic combination
w, V = np.linalg.eigh(CLs + np.pi * CRs)
cl = np.real(np.diag(V.conj().T @ CLs @ V)); cr = np.real(np.diag(V.conj().T @ CRs @ V))
from collections import Counter
cnt = Counter((round(a, 3), round(b, 3)) for a, b in zip(cl, cr))
lab = {0.0: 1, 0.75: 2, 2.0: 3, 3.75: 4}
P("   Spin(4) content of Sym^3(4) = 20: " + " + ".join(f"({lab.get(k[0],k[0])},{lab.get(k[1],k[1])})x{v//(lab.get(k[0],1)*lab.get(k[1],1))}" for k, v in sorted(cnt.items())))
# Lambda^3
from itertools import combinations, permutations
basisA = []
for idx in combinations(range(4), 3):
    v = np.zeros(64, complex)
    for p in permutations(range(3)):
        sgn = np.linalg.det(np.eye(3)[list(p)])
        q = [idx[i] for i in p]
        v[q[0] * 16 + q[1] * 4 + q[2]] += sgn
    basisA.append(v / np.linalg.norm(v))
Ba = np.array(basisA).T
CLa = Ba.conj().T @ CL @ Ba; CRa = Ba.conj().T @ CR @ Ba
w, V = np.linalg.eigh(CLa + np.pi * CRa)
cnt = Counter((round(np.real((V.conj().T @ CLa @ V)[i, i]), 3), round(np.real((V.conj().T @ CRa @ V)[i, i]), 3)) for i in range(4))
P("   Spin(4) content of Lambda^3(4) = 4bar: " + " + ".join(f"({lab.get(k[0],k[0])},{lab.get(k[1],k[1])})" for k in sorted(cnt)) + "  -> the 4bar trio is again a Dirac-like spinor")

# ---------------- (E) clock breaking ----------------
P("\n(E) If the protecting chiral symmetry were the rotor Spin(4): the clock term Delta*Gamma4 breaks it explicitly at the layer scale.")
E0 = 0.5565e-3
for M_c in [74e6, 148e6]:
    B0 = 5.17 * M_c
    for m_br in [E0, 1e-6]:
        P(f"   M = {M_c/1e6:.0f} MeV, explicit breaking per constituent {m_br:.1e} eV -> m_pseudo = sqrt(2 m_br B0) = {np.sqrt(2*m_br*B0):.2e} eV")
P("   -> a 6-12 meV pseudo-Goldstone needs explicit breaking ~1e-14-1e-13 eV (Q1): the clock-locked Spin(4) (1238: L = R to 8e-3 rad)")
P("      cannot be the protecting symmetry. It must be a separate (flavour) chiral symmetry of the trios [D, conditional on the identification].")

open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "v2_vacuum_out.txt"), "w").write("\n".join(out) + "\n")
print("\n".join(out))
