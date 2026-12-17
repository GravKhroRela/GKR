"""Q2: spectra of rotor Hamiltonians on a trio; N/Delta theorem via double commutant."""
import itertools
import numpy as np
from common import *

N = 3
P12, P23, P13 = transposition(0, 1, N), transposition(1, 2, N), transposition(0, 2, N)
C = P12 @ P23
K = P12 + P23 + P13
Ptriv, Pmix, Psign = np.load('tmp/q1_projs.npy')
Ssum = [collective(s, N) for s in SPIN]; S2 = casimir(Ssum)
Tsum = [collective(t, N) for t in ISO]; T2 = casimir(Tsum)
GEN = [collective(x, N) for x in SO5]
Csp = casimir(GEN) / 4.0
I64 = np.eye(64)

# pair projectors on sites (i,j): P0 = |Omega><Omega|, P2 = (1 - P_ij)/2 - P0 (quintet 5), P10 = (1 + P_ij)/2
J = np.kron(sx, 1j * sy)
Om = (J / np.linalg.norm(J)).flatten()
P0_2 = np.outer(Om, Om.conj())
Pswap2 = transposition(0, 1, 2)
P2_2 = (np.eye(16) - Pswap2) / 2 - P0_2
# check quintet is so(5) irrep with Casimir 4
G2 = [collective(x, 2) for x in SO5]
C2_2 = casimir(G2) / 4
print('pair channels: tr P0 =', round(np.trace(P0_2).real), ' tr P2 =', round(np.trace(P2_2).real),
      ' Casimir on P2 range =', round((np.trace(C2_2 @ P2_2) / np.trace(P2_2)).real, 6))

def embed_pair(op16, i, j):
    """embed a two-site operator on sites (i,j) of the trio"""
    k = [x for x in range(3) if x not in (i, j)][0]
    full = np.kron(op16, I4)              # acts on (i,j,k) ordering
    perm = [i, j, k]                      # slot -> site
    # P maps slot ordering to site ordering
    Pm = perm_op(perm, 3)
    return Pm @ full @ Pm.T

P0 = sum(embed_pair(P0_2, i, j) for i, j in itertools.combinations(range(3), 2))
P2 = sum(embed_pair(P2_2, i, j) for i, j in itertools.combinations(range(3), 2))
assert np.allclose(P0 + P2, (3 * I64 - K) / 2)

def sector_table(H, name):
    w, V = np.linalg.eigh(H)
    rows = []
    for e in sorted(set(np.round(w, 8))):
        sel = np.abs(w - e) < 1e-7
        Vs = V[:, sel]
        Pe = Vs @ Vs.conj().T
        wt = [np.trace(Pe @ p).real for p in (Ptriv, Pmix, Psign)]
        s2 = np.trace(Pe @ S2).real / sel.sum()
        rows.append((e, sel.sum(), wt))
    print(f'\n{name}')
    for e, d, wt in rows:
        print(f'   E = {e:+.6f}  deg {d:2d}   [20: {wt[0]:.0f}, mixed: {wt[1]:.0f}, 4bar: {wt[2]:.0f}]')
    return rows

Jc = 1.0
sector_table(Jc * (2 * I64 - C - C.conj().T), 'cycle energy 3JQ^2 = J(2 - C - C^dag), J=1')
sector_table(-Jc * K, '-J K, J=+1')
sector_table(+Jc * K, '-J K, J=-1')
sector_table(Csp, '+Casimir Sp(4) (collective)')
sector_table(-Csp, '-Casimir Sp(4)')
for U0, U2 in [(1, 1), (1, 0.3), (0.3, 1), (-1, 1), (1, -1), (-1, -0.5)]:
    sector_table(U0 * P0 + U2 * P2, f'U0 P0 + U2 P2, U0={U0}, U2={U2}')

# identity: Casimir in terms of pair projectors
P10 = (3 * I64 + K) / 2
print('\nCasimir = 15/2 + sum_pairs(-5 P0 - P2 + P10) :', np.allclose(Csp, 7.5 * I64 - 5 * P0 - P2 + P10))
print('Q^2 = (2 - C - C^dag)/3 ; 3 - K vs 3Q^2 on triv/mixed/sign:',
      [round((np.trace((3 * I64 - K) @ p) / np.trace(p)).real, 3) for p in (Ptriv, Pmix, Psign)],
      [round((np.trace((2 * I64 - C - C.conj().T) @ p) / np.trace(p)).real, 3) for p in (Ptriv, Pmix, Psign)])

# uniform field
def HDelta(y, D, Es=1.0):
    yv = np.array(y, float)
    return Es * ((yv @ yv / 2 + D ** 2) * I4 - D * (sum(yv[i] * G[i] for i in range(3)) + D * G[3]))
for y, D in [((0, 0, 0.3), 0.1), ((0.2, 0.1, 0.25), 0.05), ((0, 0, 0), 0.2)]:
    h = HDelta(y, D)
    print(f'\nsingle-site H_Delta(y={y}, Delta={D}) eigenvalues:', np.round(np.linalg.eigvalsh(h), 6))
    Hf = collective(h, N)
    rows = sector_table(Hf, f'sum_i H_Delta(y={y}, Delta={D})')
    w, V = np.linalg.eigh(Hf)
    V0 = V[:, np.abs(w - w[0]) < 1e-8]
    print('   ground: <S^2> =', round(np.trace(V0.conj().T @ S2 @ V0).real / V0.shape[1], 4),
          ', <T^2> =', round(np.trace(V0.conj().T @ T2 @ V0).real / V0.shape[1], 4))
    # restricted to the 20: spectrum and (S,I) content of each level
    w20, V20 = np.linalg.eigh(Ptriv)
    B = V20[:, w20 > .5]
    h20 = B.conj().T @ Hf @ B
    e, U = np.linalg.eigh(h20)
    for lev in sorted(set(np.round(e, 8))):
        Vl = B @ U[:, np.abs(e - lev) < 1e-7]
        print(f'   in 20: E={lev:.6f} deg {Vl.shape[1]}  weight on S=1/2: {np.trace(Vl.conj().T @ (S2 - 3.75 * I64) / (0.75 - 3.75) @ Vl).real:.3f}')
    print('   [Hf, Casimir] = 0:', np.allclose(Hf @ Csp, Csp @ Hf), '  [Hf, K] = 0:', np.allclose(Hf @ K, K @ Hf),
          '  [Hf, S^2] = 0:', np.allclose(Hf @ S2, S2 @ Hf))

# ---------- theorem: N vs Delta ----------
print('\n=== N / Delta theorem ===')
S3els = [I64, P12, P23, P13, C, C @ C]
e12 = embed_pair(P0_2, 0, 1)
brauer = S3els + [p @ e12 @ q for p in S3els for q in S3els]
Bm = np.array([b.flatten() for b in brauer])
u, sv, vh = np.linalg.svd(Bm, full_matrices=False)
basis_Sp = [v.reshape(64, 64) for v in vh[sv > 1e-9 * sv[0]].conj()]
print('dim span(Brauer diagrams) =', len(basis_Sp))
print('  all commute with collective so(5):', max(np.linalg.norm(g @ b - b @ g) for g in GEN for b in basis_Sp) < 1e-9)
# check that it is the full Sp(4) commutant: dim from multiplicities 20:1, 16:2, 4:3 -> 1+4+9 = 14
# commutant of A = elements of span commuting with P12, P23 (small linear problem)
nb = len(basis_Sp)
Mlin = np.array([[ (X @ b - b @ X).flatten() for b in basis_Sp] for X in (P12, P23)])  # 2 x nb x 4096
Mlin = np.concatenate([Mlin[0].T, Mlin[1].T], axis=0)
u2, s2v, vh2 = np.linalg.svd(Mlin, full_matrices=True)
null = vh2[np.sum(s2v > 1e-9):].conj()
comm_A = [sum(c[k] * basis_Sp[k] for k in range(nb)) for c in null]
print('dim commutant of A = <so(5)_coll, S3> :', len(comm_A), '(expected 4: blocks 20, (16,2), (4,2), (4,sign))')
def in_A(X):
    return max(np.linalg.norm(X @ Y - Y @ X) for Y in comm_A) < 1e-8
print('S^2 in A:', in_A(S2), ';  T^2 in A:', in_A(T2), ';  T_z^2 in A:', in_A(Tsum[2] @ Tsum[2]),
      '; sum_{i<j} sigma_i.sigma_j in A:', in_A(2 * S2 - 4.5 * I64))
w20, V20 = np.linalg.eigh(Ptriv); B = V20[:, w20 > .5]
def comm_restricted(ops, Bas):
    d = Bas.shape[1]
    Gram = np.zeros((d * d, d * d), dtype=complex)
    for A_ in ops:
        a = Bas.conj().T @ A_ @ Bas
        L = np.kron(a, np.eye(d)) - np.kron(np.eye(d), a.T)
        Gram += L.conj().T @ L
    w, V = np.linalg.eigh(Gram)
    return int(np.sum(w < 1e-9 * max(1, w.max())))
print('commutant of so(5)_coll restricted to the 20 (Burnside: 1 => A|20 = End(20)):', comm_restricted(GEN, B))
print('commutant of spin x isospin inside End(20):', comm_restricted(Ssum + Tsum, B), '(2 => {a P_N + b P_Delta} = f(S))')
print('Sp(4)-commutant restricted to the 20:', np.linalg.matrix_rank(np.array([(B.conj().T @ X @ B).flatten() for X in basis_Sp]), tol=1e-8), '(1 => scalar => N and Delta degenerate)')
print('S^2 on the 20: N ->', 0.75, ', Delta ->', 3.75, ' => Delta - N = 3 J_s for H = J_s S^2')
# degree-1 candidates: collective so(5) elements commuting with spin and isospin
Bgen = np.array([g.flatten() for g in GEN])
M1 = np.concatenate([np.array([(X @ g - g @ X).flatten() for g in GEN]).T for X in Ssum + Tsum], axis=0)
print('collective so(5) elements commuting with spin x isospin:', M1.shape[1] - np.linalg.matrix_rank(M1, tol=1e-9))
M1s = np.concatenate([np.array([(X @ g - g @ X).flatten() for g in GEN]).T for X in Ssum], axis=0)
print('collective so(5) elements commuting with spin only:', M1s.shape[1] - np.linalg.matrix_rank(M1s, tol=1e-9), '(Gamma4 = 2 T_z)')
np.save('tmp/basis_Sp.npy', np.array(basis_Sp))
