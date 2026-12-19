"""1238 / V - Q2: can n and m of 'Origine geometrique de la mesure' be the self-dual / anti-self-dual (L / R) vectors ?
(1) oriented 2-planes of R^4 <-> S^2 x S^2 ; L and R act separately ; n.m = 2|P e4|^2 - 1 ; Haar -> n.m uniform
(2) spinor version: L and R Bloch vectors of a Haar state of C^4 ; one-chiral-group invariance suffices ; diagonal does not
(3) six-rotor Spin(5) singlet in Sym^3 x Sym^3 : uniqueness, one-rotor marginal = I/4, local non-invariance, two-rotor correlations
(4) ensemble ambiguity : I/4 = mixtures with n.m == c for any c ; covariant freezing gives uniform iff rho_1 = I/4
"""
import sys
sys.dont_write_bytecode = True
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itertools
import numpy as np
from lib1238 import G, I4, I2, PAULI, Sig, JLR, casimir, comm, rot_axis_angle, haar_su2, rand_unit, ks_uniform

rng = np.random.default_rng(38)
out = []
P = lambda *a: out.append(" ".join(str(x) for x in a))

# ============================================================ (1) 2-planes of R^4
def nm_plane(u, v):
    w = np.outer(u, v) - np.outer(v, u)            # bivector, indices 0..3, axis 3 = clock axis e4
    E = w[:3, 3]
    Bv = np.array([w[1, 2], w[2, 0], w[0, 1]])
    return E + Bv, E - Bv


def qmul(a, b):
    """quaternion product, components (x1,x2,x3,x4) with x4 the real part"""
    a1, a2, a3, a0 = a; b1, b2, b3, b0 = b
    return np.array([a0*b1 + a1*b0 + a2*b3 - a3*b2,
                     a0*b2 - a1*b3 + a2*b0 + a3*b1,
                     a0*b3 + a1*b2 - a2*b1 + a3*b0,
                     a0*b0 - a1*b1 - a2*b2 - a3*b3])


N = 400000
X = rng.normal(size=(N, 4)); Y = rng.normal(size=(N, 4))
X /= np.linalg.norm(X, axis=1)[:, None]
Y -= (np.sum(X * Y, 1))[:, None] * X; Y /= np.linalg.norm(Y, axis=1)[:, None]
NM = np.array([nm_plane(X[i], Y[i]) for i in range(2000)])
P("(1) oriented unit 2-planes of R^4 (axis 4 = clock axis)")
P(f"    |n| = |m| = 1 : max err {max(np.abs(np.linalg.norm(NM[:,0],axis=1)-1).max(), np.abs(np.linalg.norm(NM[:,1],axis=1)-1).max()):.1e}")
pe4 = X[:2000, 3]**2 + Y[:2000, 3]**2
P(f"    n.m = 2|P_plane e4|^2 - 1 = cos(2 theta) : max err {np.abs(np.sum(NM[:,0]*NM[:,1],1) - (2*pe4-1)).max():.1e}")
# left / right quaternion multiplication act on n and m separately
eL = eR = 0.0
for _ in range(200):
    g = rand_unit(rng, 4); u, v = X[_], Y[_]
    n0, m0 = nm_plane(u, v)
    nL, mL = nm_plane(qmul(g, u), qmul(g, v))
    nR, mR = nm_plane(qmul(u, g), qmul(v, g))
    # left mult. keeps one vector, rotates the other rigidly (check: fixed one unchanged, rotated one keeps dot products)
    eL = max(eL, min(np.abs(mL - m0).max(), np.abs(nL - n0).max()))
    eR = max(eR, min(np.abs(mR - m0).max(), np.abs(nR - n0).max()))
which_L = 'm fixed, n rotated' if np.abs(nm_plane(qmul(g, u), qmul(g, v))[1] - nm_plane(u, v)[1]).max() < 1e-12 else 'n fixed, m rotated'
which_R = 'm fixed, n rotated' if np.abs(nm_plane(qmul(u, g), qmul(v, g))[1] - nm_plane(u, v)[1]).max() < 1e-12 else 'n fixed, m rotated'
P(f"    left multiplication x -> g x : {which_L} (err {eL:.1e}) ; right multiplication x -> x g : {which_R} (err {eR:.1e})")
P("    => G~(2,4) = S^2 x S^2 with SU(2)_L x SU(2)_R acting factor by factor; the diagonal (rotations fixing e4) rotates both")
NMall = np.empty((N,))
nall = np.empty((N, 3)); mall = np.empty((N, 3))
w = np.einsum('ia,ib->iab', X, Y); w = w - w.transpose(0, 2, 1)
E = w[:, :3, 3]; Bv = np.stack([w[:, 1, 2], w[:, 2, 0], w[:, 0, 1]], 1)
nall, mall = E + Bv, E - Bv
c = np.sum(nall * mall, 1)
D, sD = ks_uniform(c, -1, 1)
z = 6 * np.abs(c) / 3
P(f"    Haar planes (N={N}): KS distance of n.m to U(-1,1) = {D:.4f} (sqrt(N) D = {sD:.2f}; 5% critical 1.36)")
P(f"    corr(n_i, m_j) max |.| = {np.abs(np.corrcoef(nall.T, mall.T)[:3, 3:]).max():.4f} ; z = 6 Delta = 2|n.m| : <z> = {z.mean():.4f} (1), 2<z^2> = {2*np.mean(z**2):.4f} (8/3 = 2.6667)")
P("    diagonal-SO(3) orbits on S^2 x S^2 are labelled by n.m only: any slice-isotropic Delta(n, m) is a function of n.m")

# ============================================================ (2) spinor version
chi5 = G[4]
wv, U = np.linalg.eigh(chi5)
Lb = U[:, wv > 0]; Rb = G[3] @ Lb; B = np.hstack([Lb, Rb])
tau = [1j * (Lb.conj().T @ G[3] @ G[i] @ Lb) for i in range(3)]


def nm_spinor(psi):
    pc = B.conj().T @ psi
    a, b = pc[:2], pc[2:]
    n = np.array([np.vdot(a, t @ a).real for t in tau]) / np.vdot(a, a).real
    m = np.array([np.vdot(b, t @ b).real for t in tau]) / np.vdot(b, b).real
    return n, m


def nm_batch(Psi):
    pc = Psi @ B.conj()        # rows: components in chiral basis  (B^+ psi)^T = psi^T B^*
    a, b = pc[:, :2], pc[:, 2:]
    n = np.stack([np.einsum('ij,jk,ik->i', a.conj(), t, a).real for t in tau], 1) / np.sum(np.abs(a)**2, 1)[:, None]
    m = np.stack([np.einsum('ij,jk,ik->i', b.conj(), t, b).real for t in tau], 1) / np.sum(np.abs(b)**2, 1)[:, None]
    return n, m


Ns = 300000
Psi = rng.normal(size=(Ns, 4)) + 1j * rng.normal(size=(Ns, 4)); Psi /= np.linalg.norm(Psi, axis=1)[:, None]
n, m = nm_batch(Psi)
c = np.sum(n * m, 1)
D, sD = ks_uniform(c, -1, 1)
H2, _, _ = np.histogram2d(n[:, 2], m[:, 2], bins=10, range=[[-1, 1], [-1, 1]])
exp = np.outer(H2.sum(1), H2.sum(0)) / H2.sum()
chi2 = np.sum((H2 - exp)**2 / exp)
P("(2) spinor of the rotor, Haar on CP^3 (Spin(5)-invariant): n, m = Bloch vectors of the L and R halves")
P(f"    KS of n.m to U(-1,1): sqrt(N) D = {sD:.2f} ; max |corr(n_i, m_j)| = {np.abs(np.corrcoef(n.T, m.T)[:3,3:]).max():.4f} ;"
  f" chi2 independence (n_z, m_z), 81 dof: {chi2:.1f}")
# only SU(2)_L invariant ensemble: psi = (gL chi_a, chi_b) with chi_b fixed (in the chiral basis)
chia = np.array([1, 0], complex); chib = np.array([0.6, 0.8j])
PsiL = np.empty((Ns // 3, 4), complex)
for i in range(Ns // 3):
    pc = np.r_[haar_su2(rng) @ chia * 0.3, chib * np.sqrt(1 - 0.09)]
    PsiL[i] = B @ pc
n, m = nm_batch(PsiL); c = np.sum(n * m, 1)
P(f"    only-L-invariant ensemble (R half frozen): KS sqrt(N) D = {ks_uniform(c, -1, 1)[1]:.2f} -> n.m uniform: ONE chiral group suffices")
# diagonal-only invariant ensemble with fixed relative orientation n.m = c (ordinary rotations + random relative phase)
def spinor_bloch(v):
    """unit 2-spinor whose Bloch vector in the tau frame is v"""
    wv_, Vv = np.linalg.eigh(sum(v[i] * tau[i] for i in range(3)))
    return Vv[:, -1]


for cfix in (1.0, 0.3, -0.6):
    PsiD = []
    for i in range(20000):
        nv = rand_unit(rng)
        wperp = rand_unit(rng); wperp -= (wperp @ nv) * nv; wperp /= np.linalg.norm(wperp)
        mv = cfix * nv + np.sqrt(1 - cfix**2) * wperp
        a = spinor_bloch(nv); b = spinor_bloch(mv) * np.exp(1j * rng.uniform(0, 2 * np.pi))
        PsiD.append(B @ (np.r_[a, b] / np.sqrt(2)))
    PsiD = np.array(PsiD)
    n, m = nm_batch(PsiD); c = np.sum(n * m, 1)
    rho = PsiD.T @ PsiD.conj() / len(PsiD)
    P(f"    diagonal-only ensemble with n.m = {cfix:+.1f}: n.m in [{c.min():+.4f}, {c.max():+.4f}] (no spread);  max|rho - I/4| = {np.abs(rho - I4/4).max():.4f} (MC noise ~0.004)")
P("    => n.m uniform needs invariance under a CHIRAL SU(2); the diagonal (ordinary rotations) leaves n.m arbitrary;")
P("       and the one-rotor density matrix cannot tell the difference (rho = I/4 in both cases, up to MC noise).")

# ============================================================ (3) six-rotor singlet
S10 = [Sig(a, b) for a in range(5) for b in range(a + 1, 5)]


def site_op(op, k, n_sites):
    mats = [I4] * n_sites; mats[k] = op
    r = mats[0]
    for x in mats[1:]:
        r = np.kron(r, x)
    return r


# symmetric subspace of (C^4)^3
dim3 = 64
perms = list(itertools.permutations(range(3)))
Psym = np.zeros((dim3, dim3))
for p in perms:
    Pm = np.zeros((dim3, dim3))
    for idx in itertools.product(range(4), repeat=3):
        a = idx[0]*16 + idx[1]*4 + idx[2]
        q = tuple(idx[p[k]] for k in range(3))
        b = q[0]*16 + q[1]*4 + q[2]
        Pm[b, a] = 1
    Psym += Pm / 6
ws, Us = np.linalg.eigh(Psym)
Bs = Us[:, ws > 0.5]                                  # 64 x 20
Gen3 = [sum(site_op(s, k, 3) for k in range(3)) for s in S10]
Gs = [Bs.conj().T @ g @ Bs for g in Gen3]             # 20 x 20 generators on Sym^3
Cas20 = sum(g @ g for g in Gs)
P(f"(3) Sym^3(4): dim {Bs.shape[1]}, Spin(5) Casimir = {np.round(np.linalg.eigvalsh(Cas20)[[0,-1]],6)} (irreducible: single value)")
I20 = np.eye(Bs.shape[1])
Gp = [np.kron(g, I20) + np.kron(I20, g) for g in Gs]
CasP = sum(g @ g for g in Gp)
wc, Vc = np.linalg.eigh(CasP)
nzero = np.sum(np.abs(wc) < 1e-9)
P(f"    20 x 20 : number of Spin(5) singlets = {nzero}  (lowest Casimir eigenvalues {np.round(wc[:3],6)})")
cvec = Vc[:, 0]
Psi6 = np.kron(Bs, Bs) @ cvec                       # 4096 vector
Psi6 /= np.linalg.norm(Psi6)
T = Psi6.reshape([4] * 6)
inv = max(np.linalg.norm(sum(np.tensordot(s, T, axes=([1], [k])).transpose(
    [*range(1, k+1), 0, *range(k+1, 6)]) for k in range(6)).ravel()) for s in S10)
P(f"    singlet invariance: max ||Sum_k Sigma^(k) Psi|| = {inv:.1e}")
rho1 = np.tensordot(T, T.conj(), axes=([1, 2, 3, 4, 5], [1, 2, 3, 4, 5]))
P(f"    one-rotor marginal rho_1 = I/4 : max err {np.abs(rho1 - I4/4).max():.1e}  (Schur: the 4 is irreducible under Spin(5))")
JL, JR = JLR((0, 1, 2, 3))
for alpha in (np.pi, 2 * np.pi):
    wj, Vj = np.linalg.eigh(JL[2]); Uz = Vj @ np.diag(np.exp(-1j * alpha * wj)) @ Vj.conj().T
    ov = np.vdot(Psi6, np.tensordot(Uz, T, axes=([1], [0])).ravel())
    P(f"    local SU(2)_L rotation of rotor 1 by {alpha/np.pi:.0f} pi : |<Psi|U|Psi>| = {abs(ov):.4f}  (=|Tr rho_1 U| ; 1 would mean local invariance)")


def corr2(A, Bop, i, j):
    """<A^(i) . B^(j)> summed over components"""
    tot = 0.0
    for a, b in zip(A, Bop):
        X1 = np.tensordot(a, T, axes=([1], [i])); X1 = np.moveaxis(X1, 0, i)
        X2 = np.tensordot(b, X1, axes=([1], [j])); X2 = np.moveaxis(X2, 0, j)
        tot += np.vdot(T.ravel(), X2.ravel()).real
    return tot


P("    two-rotor correlations in the singlet (rotors 1,2 = same trio ; 1,4 = different trios):")
for (i, j) in ((0, 1), (0, 3)):
    P(f"      ({i+1},{j+1}): <J_L.J_L> = {corr2(JL, JL, i, j):+.4f}  <J_R.J_R> = {corr2(JR, JR, i, j):+.4f}  <J_L.J_R> = {corr2(JL, JR, i, j):+.4f}"
      f"  <Sigma.Sigma>(10 gens) = {corr2(S10, S10, i, j):+.4f}")
P("      (product state would give 0) -> registers taken on two different rotors of the singlet are NOT independent")
# same-rotor L-R correlation: Tr(rho1 J_L^a J_R^b) = 0
P(f"    same rotor: max |Tr(rho_1 J_L^a J_R^b)| = {max(abs(np.trace(rho1 @ a @ b)) for a in JL for b in JR):.1e}")

# ============================================================ (4) covariant freezing
P("(4) freezing the register by a Spin(5)-covariant measurement (density 4<psi|rho|psi> on CP^3)")
Psi = rng.normal(size=(Ns, 4)) + 1j * rng.normal(size=(Ns, 4)); Psi /= np.linalg.norm(Psi, axis=1)[:, None]
n, m = nm_batch(Psi); c = np.sum(n * m, 1)
Pm4 = 0.5 * (I4 - G[3])
yv = np.array([0.3, 0, 0]); Dl = 0.2
Hf = 0.5 * (yv @ yv + 2 * Dl**2) * I4 + Dl * (sum(yv[i] * G[i] for i in range(3)) + Dl * G[3])
ev, V = np.linalg.eigh(Hf); Pg = V[:, :2] @ V[:, :2].conj().T
cases = {'rho_1 = I/4 (singlet marginal)': rho1, 'rho_1 = P_-/2 (blocked, mixed in its doublet)': Pm4 / 2,
         'rho_1 = free ground doublet / 2, y = 0.3, Delta = 0.2': Pg / 2,
         'rho_1 = chirality-polarised (3/4 L, 1/4 R)': 0.75 * 0.5 * (I4 + G[4]) / 2 + 0.25 * 0.5 * (I4 - G[4]) / 2}
psi_b = Pm4 @ np.array([1, 0.3, -0.2j, 0.5]); psi_b /= np.linalg.norm(psi_b)
cases['pure blocked state (its own n.m = +1)'] = np.outer(psi_b, psi_b.conj())
psi_r = rng.normal(size=4) + 1j * rng.normal(size=4); psi_r /= np.linalg.norm(psi_r)
cases['random pure state'] = np.outer(psi_r, psi_r.conj())
for name, rho in cases.items():
    rho = rho / np.trace(rho).real
    wgt = 4 * np.einsum('ij,jk,ik->i', Psi.conj(), rho, Psi).real
    hist, _ = np.histogram(c, bins=8, range=(-1, 1), weights=wgt)
    hist = hist / hist.sum() * 8 / 2
    P(f"    {name:55s}: <n.m> = {np.average(c, weights=wgt):+.4f} ; density of n.m on 8 bins (uniform = 0.5): {np.round(hist, 3)}")
    P(f"    {'':55s}  <n> = {np.round(np.average(n, axis=0, weights=wgt), 3)}, <m> = {np.round(np.average(m, axis=0, weights=wgt), 3)}"
      f" (n, m need not be isotropic), KS(weighted, 8 bins) max dev {np.abs(hist - 0.5).max():.3f}")
P("    => under a covariant readout n.m is uniform for EVERY one-rotor state (pure or mixed, blocked or free):")
P("       the weight 4<psi|rho|psi> is a + b.n + c.m after the free relative phase is averaged, and E[n | n.m] averages to 0.")
P("       The singlet is therefore neither needed nor sufficient: what fixes the measure is the covariance of the readout.")

open(__file__.replace('.py', '_out.txt'), 'w').write("\n".join(out) + "\n")
print("\n".join(out))
