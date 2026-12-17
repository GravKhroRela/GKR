"""Q1: conservation of the duo charge Q = Q123 + Q456 (dossier 1199, verifier V).

All checks are done in the 14-dimensional space of Spin(5) singlets of six rotors,
plus a few full-space checks (singlet count, collective generators).
"""
import itertools
import numpy as np
from v1199_common import *

rng = np.random.default_rng(1199)
np.set_printoptions(precision=6, suppress=True, linewidth=140)


def section(t):
    print('\n' + '=' * 78 + '\n' + t + '\n' + '=' * 78)


# ---------------------------------------------------------------- algebra
section('0. Algebra: usp(4,J), singlet space')
gens, vecs = split_u4()
print('dim usp(4,J) generators =', len(gens), ' ; vector (traceless, J-symmetric) =', len(vecs))
# closure check
def comm(a, b):
    return a @ b - b @ a
G = np.array([g.ravel() for g in gens]).T
res = 0
for a in gens:
    for b in gens:
        c = comm(a, b)
        coef, *_ = np.linalg.lstsq(G, (1j * c).ravel(), rcond=None)
        res = max(res, np.linalg.norm(G @ coef - (1j * c).ravel()))
print('closure residual of i[X,Y] in span(gens):', res)
# vectors transform among themselves under gens
Vm = np.array([v.ravel() for v in vecs]).T
res = 0
for a in gens:
    for v in vecs:
        c = 1j * comm(a, v)
        coef, *_ = np.linalg.lstsq(Vm, c.ravel(), rcond=None)
        res = max(res, np.linalg.norm(Vm @ coef - c.ravel()))
print('i[gen, vec] stays in span(vecs): residual', res)

B, gram, s = singlet_basis()
print('15 matchings: Gram rank =', B.shape[1], ' singular values (smallest 3):', s[-3:])

# independent count of singlets: kernel of the collective Casimir on the full space
def coll(op):
    def f(psi):
        out = np.zeros_like(psi)
        for i in range(NS):
            out = out + apply_1site(psi, op, i)
        return out
    return f

# Casimir restricted test: collective generators annihilate the singlet basis
psiB = B.reshape((4,) * NS + (B.shape[1],)).astype(complex)
mx = 0
for g in gens:
    mx = max(mx, np.abs(coll(g)(psiB)).max())
print('max |G_coll s| over generators and singlets:', mx)

# count singlets independently: power-free method via character integration is heavy;
# instead build the Casimir in the S_z-like weight-zero sector of the full space.
# Use sparse Lanczos-free approach: dense Casimir on the full space (4096) in float.
def casimir_apply(psi):
    out = np.zeros_like(psi)
    for g in gens:
        t = coll(g)(psi)
        out = out + coll(g)(t)
    return out
# restrict to weight-zero subspace of the Cartan (diagonal generators) to save memory
diag_gens = [np.diag([1., 0, 0, -1]), np.diag([0., 1, -1, 0])]
for h in diag_gens:
    assert np.allclose(h.T @ J + J @ h, 0)
print('diagonal generators (Cartan):', len(diag_gens))
w = np.zeros((len(diag_gens), 4 ** NS))
idx = np.array(list(itertools.product(range(4), repeat=NS)))
for k, g in enumerate(diag_gens):
    d = np.diag(g).real
    w[k] = d[idx].sum(axis=1)
zero = np.where(np.all(np.abs(w) < 1e-9, axis=0))[0]
print('weight-zero states:', len(zero))
E0 = np.zeros((4 ** NS, len(zero)))
E0[zero, np.arange(len(zero))] = 1
C2 = restrict(E0, casimir_apply)
ev = np.linalg.eigvalsh((C2 + C2.conj().T) / 2)
print('Casimir zero modes in weight-zero sector (= number of singlets):', int(np.sum(np.abs(ev) < 1e-8)))

# ---------------------------------------------------------------- permutations on singlets
section('1. S6 on the singlet space; Q123, Q456')
r = B.shape[1]
def Pmat(perm):
    return restrict(B, lambda psi: apply_perm(psi, perm))

perms = list(itertools.permutations(range(NS)))
R = {p: Pmat(list(p)) for p in perms}
print('representation of S6 on singlets built:', len(R), 'matrices; unitary check:',
      max(np.abs(M @ M.conj().T - np.eye(r)).max() for M in list(R.values())[:50]))

T = sum(Pmat(perm_swap(i, j)) for i in range(NS) for j in range(i + 1, NS))
evT, UT = np.linalg.eigh((T + T.conj().T) / 2)
print('eigenvalues of sum of transpositions on singlets:', np.round(evT, 8))
print('  expected content sums: (3,3) -> +3 (x5) ; (2,2,1,1) -> -5 (x9)')
P33 = UT[:, np.abs(evT - 3) < 1e-6]
P2211 = UT[:, np.abs(evT + 5) < 1e-6]
print('dim (3,3) =', P33.shape[1], ' dim (2,2,1,1) =', P2211.shape[1])

C1 = Pmat(cycle(0, 1, 2))
C2c = Pmat(cycle(3, 4, 5))
Q1 = (C1 - C1.conj().T) / (1j * np.sqrt(3))
Q2 = (C2c - C2c.conj().T) / (1j * np.sqrt(3))
print('Q123 Hermitian:', np.allclose(Q1, Q1.conj().T), ' [Q123,Q456]=0:', np.allclose(Q1 @ Q2, Q2 @ Q1))
print('Q123 purely imaginary in the real singlet basis:', np.allclose(Q1.real, 0))
print('C1 eigenvalues on singlets:', np.round(np.linalg.eigvals(C1), 6))
# joint spectrum
def joint(Pbasis, label):
    A = Pbasis.conj().T @ (Q1 + np.pi * Q2) @ Pbasis
    ev = np.linalg.eigvalsh((A + A.conj().T) / 2)
    pairs = []
    for e in ev:
        found = None
        for q1 in (-1, 0, 1):
            for q2 in (-1, 0, 1):
                if abs(e - (q1 + np.pi * q2)) < 1e-6:
                    found = (q1, q2)
        pairs.append(found)
    from collections import Counter
    print(label, dict(Counter(pairs)))
    return pairs
joint(P33, 'joint (Q123,Q456) on (3,3):')
joint(P2211, 'joint (Q123,Q456) on (2,2,1,1):')
joint(np.eye(r), 'joint (Q123,Q456) on all 14 singlets:')

# ---------------------------------------------------------------- Q1(a)
section('1(a). S6 x Spin(5)-invariant Hamiltonians on the singlets')
# Spin(5)-invariant operators restricted to singlets span all of M_14 (singlet multiplicity space is
# irreducible for the commutant); check that two-body generators generate the full matrix algebra
SW = {(i, j): Pmat(perm_swap(i, j)) for i in range(NS) for j in range(i + 1, NS)}
PO = {}
for i in range(NS):
    for j in range(i + 1, NS):
        PO[(i, j)] = restrict(B, lambda psi, i=i, j=j: apply_2site(psi, POMEGA, i, j))
gensalg = list(SW.values()) + list(PO.values())
# dimension of generated algebra
basis = [np.eye(r)]
def span_dim(mats):
    M = np.array([m.ravel() for m in mats])
    return np.linalg.matrix_rank(M, tol=1e-8)
cur = [np.eye(r)] + gensalg
for it in range(4):
    new = cur + [a @ b for a in cur[:60] for b in gensalg]
    M = np.array([m.ravel() for m in new])
    u, s_, vt = np.linalg.svd(M, full_matrices=False)
    rk = int(np.sum(s_ > 1e-8 * s_[0]))
    cur = [vt[k].reshape(r, r) for k in range(rk)]
    print('  algebra generated by SWAP_ij and P^Omega_ij on singlets: dim after', it + 1, 'products =', rk)
    if rk == r * r:
        break

def s6_average(M):
    out = np.zeros_like(M)
    for p in perms:
        out = out + R[p] @ M @ R[p].conj().T
    return out / len(perms)

for trial in range(3):
    X = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
    H = s6_average(X + X.conj().T)
    h33 = P33.conj().T @ H @ P33
    h22 = P2211.conj().T @ H @ P2211
    off = P33.conj().T @ H @ P2211
    e33 = np.linalg.eigvalsh(h33)
    e22 = np.linalg.eigvalsh(h22)
    print(f'  random S6-averaged H #{trial}: spread on (3,3) = {np.ptp(e33):.2e}, '
          f'spread on (2,2,1,1) = {np.ptp(e22):.2e}, |mixing| = {np.abs(off).max():.2e}, '
          f'E(3,3)-E(2211) = {e33.mean()-e22.mean():+.4f}')

# ---------------------------------------------------------------- Q1(b)
section('1(b). Hamiltonians of indissociable trios, invariant under (Z3 x Z3) x| Z2')
c1 = cycle(0, 1, 2)
c2 = cycle(3, 4, 5)
sw = [3, 4, 5, 0, 1, 2]  # trio swap 1<->4, 2<->5, 3<->6 (keeps orientation)
group = set()
frontier = [tuple(range(NS))]
while frontier:
    g = frontier.pop()
    if g in group:
        continue
    group.add(g)
    for h in (c1, c2, sw):
        frontier.append(tuple(compose(list(g), h)))
group = sorted(group)
print('order of the trio group (Z3xZ3)xZ2 =', len(group))
def g_average(M):
    out = np.zeros_like(M)
    for p in group:
        out = out + R[p] @ M @ R[p].conj().T
    return out / len(group)

def label_states(H, tol=1e-7):
    ev, U = np.linalg.eigh(H)
    out = []
    for k in range(r):
        v = U[:, k]
        q1 = (v.conj() @ Q1 @ v).real
        q2 = (v.conj() @ Q2 @ v).real
        w33 = np.linalg.norm(P33.conj().T @ v) ** 2
        out.append((ev[k], q1, q2, w33))
    return out

def print_levels(H, title):
    # diagonalise inside joint (Q1,Q2) sectors to get sharp labels
    A = Q1 + np.pi * Q2
    evA, UA = np.linalg.eigh(A)
    lines = []
    for q1 in (-1, 0, 1):
        for q2 in (-1, 0, 1):
            sel = np.abs(evA - (q1 + np.pi * q2)) < 1e-6
            if not sel.any():
                continue
            Us = UA[:, sel]
            hs = Us.conj().T @ H @ Us
            e, u = np.linalg.eigh((hs + hs.conj().T) / 2)
            for k in range(len(e)):
                v = Us @ u[:, k]
                w33 = np.linalg.norm(P33.conj().T @ v) ** 2
                lines.append((e[k], q1, q2, w33))
    lines.sort()
    print(title)
    for e, q1, q2, w in lines:
        print(f'    E = {e:+.8f}   (Q123,Q456) = ({q1:+d},{q2:+d})   weight in (3,3) = {w:.4f}')
    return lines

# few-body ingredients
intra_sw = sum(SW[(i, j)] for (i, j) in [(0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5)])
intra_po = sum(PO[(i, j)] for (i, j) in [(0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5)])
inter_sw = sum(SW[(i, j)] for i in range(3) for j in range(3, 6))
inter_po = sum(PO[(i, j)] for i in range(3) for j in range(3, 6))
cyc_re = (C1 + C1.conj().T) + (C2c + C2c.conj().T)
cyc_im = 1j * (C1 - C1.conj().T) + 1j * (C2c - C2c.conj().T)
print('chiral term i(C-C^dag) summed over trios equals -sqrt3 (Q123+Q456):',
      np.allclose(cyc_im, -np.sqrt(3) * (Q1 + Q2)))
# real Z3-only three-body terms: Z3-average of P^Omega_01 SWAP_12 (+ h.c.), within each trio
A3 = PO[(0, 1)] @ SW[(1, 2)]
A3b = PO[(3, 4)] @ SW[(4, 5)]
def z3_avg(M, c):
    Cm = Pmat(c)
    return (M + Cm @ M @ Cm.conj().T + Cm @ Cm @ M @ (Cm @ Cm).conj().T) / 3
three_body = z3_avg(A3 + A3.conj().T, c1) + z3_avg(A3b + A3b.conj().T, c2)
P01 = SW[(0, 1)]
print('real Z3-averaged 3-body term commutes with P12 (S3)?', np.allclose(three_body @ P01, P01 @ three_body))
three_body_odd = z3_avg(1j * (A3 - A3.conj().T), c1) + z3_avg(1j * (A3b - A3b.conj().T), c2)
print('imaginary Z3-averaged 3-body term is Hermitian:', np.allclose(three_body_odd, three_body_odd.conj().T),
      ' nonzero:', np.abs(three_body_odd).max() > 1e-9)
QQ = Q1 @ Q2
print('Q123*Q456 is real:', np.allclose(QQ.imag, 0))

# two-body only
H2 = 0.7 * intra_sw - 1.3 * intra_po + 0.31 * inter_sw - 0.47 * inter_po
print('\n[H2, Q123] =', np.abs(H2 @ Q1 - Q1 @ H2).max(), ' [H2, Q456] =', np.abs(H2 @ Q2 - Q2 @ H2).max())
print('H2 commutes with P12 and P45 (so S3 x S3):',
      np.allclose(H2 @ SW[(0, 1)], SW[(0, 1)] @ H2), np.allclose(H2 @ SW[(3, 4)], SW[(3, 4)] @ H2))
print_levels(H2, '  levels of a two-body trio Hamiltonian H2:')

H3 = H2 + 0.23 * cyc_re + 0.19 * three_body + 0.11 * QQ
print('\nreal H3 = H2 + 3-body (Z3 only) + Q123*Q456; real:', np.allclose(H3.imag, 0),
      ' [H3,Q123] =', np.abs(H3 @ Q1 - Q1 @ H3).max())
print('H3 commutes with P12?', np.allclose(H3 @ SW[(0, 1)], SW[(0, 1)] @ H3))
L3 = print_levels(H3, '  levels of real H3:')

H4 = H3 + 0.05 * cyc_im
L4 = print_levels(H4, '\n  levels of H4 = H3 + 0.05 * i(C-C^dag) (chiral):')
H5 = H3 + 0.05 * three_body_odd
print_levels(H5, '\n  levels of H5 = H3 + 0.05 * (imaginary Z3-only 3-body term):')

# general (all-body) group-averaged Hamiltonians
print('\nGeneral G-averaged Hamiltonians (all-body):')
for trial in range(2):
    X = rng.normal(size=(r, r))
    Hr = g_average(X + X.T)
    Xc = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
    Hc = g_average(Xc + Xc.conj().T)
    for name, H in (('real', Hr), ('complex', Hc)):
        cq = max(np.abs(H @ Q1 - Q1 @ H).max(), np.abs(H @ Q2 - Q2 @ H).max())
        A = Q1 + np.pi * Q2
        evA, UA = np.linalg.eigh(A)
        def low(q1, q2):
            sel = np.abs(evA - (q1 + np.pi * q2)) < 1e-6
            Us = UA[:, sel]
            return np.linalg.eigvalsh(Us.conj().T @ H @ Us)
        epp, emm, epm, emp = low(1, 1), low(-1, -1), low(1, -1), low(-1, 1)
        print(f'  {name:7s} #{trial}: max|[H,Q]| = {cq:.1e}; spectra (+,+) {np.round(epp,5)} (-,-) {np.round(emm,5)}'
              f'  (+,-) {np.round(epm,5)} (-,+) {np.round(emp,5)}')

# ---------------------------------------------------------------- Q1(c)
section('1(c). Integer versus mod-3 conservation')
# (i) diagonal-Z3 bonds between trios: 1-4, 2-5, 3-6
bonds = SW[(0, 3)] + SW[(1, 4)] + SW[(2, 5)]
bondsO = PO[(0, 3)] + PO[(1, 4)] + PO[(2, 5)]
Hd = H3 + 0.2 * bonds - 0.15 * bondsO
C12 = C1 @ C2c
print('bond Hamiltonian (1-4,2-5,3-6): [H,C1]=', np.abs(Hd @ C1 - C1 @ Hd).max(),
      ' [H,C1 C2]=', np.abs(Hd @ C12 - C12 @ Hd).max(),
      ' [H,Q123+Q456]=', np.abs(Hd @ (Q1 + Q2) - (Q1 + Q2) @ Hd).max())
# time evolution from the lowest (+1,+1) eigenstate of H3
A = Q1 + np.pi * Q2
evA, UA = np.linalg.eigh(A)
sel = np.abs(evA - (1 + np.pi)) < 1e-6
Us = UA[:, sel]
e, u = np.linalg.eigh(Us.conj().T @ H3 @ Us)
psi0 = Us @ u[:, 0]
evH, UH = np.linalg.eigh(Hd)
projQ = {}
Qd = Q1 + Q2
evQ, UQ = np.linalg.eigh(Qd)
for q in (-2, -1, 0, 1, 2):
    S = UQ[:, np.abs(evQ - q) < 1e-6]
    projQ[q] = S @ S.conj().T
print('populations of duo charge Q = Q123+Q456 (sum, not mod 3) under the bond Hamiltonian:')
for t in (0.0, 1.0, 3.0, 10.0, 30.0):
    psit = UH @ (np.exp(-1j * evH * t) * (UH.conj().T @ psi0))
    pops = {q: float(np.real(psit.conj() @ projQ[q] @ psit)) for q in projQ}
    print(f'   t = {t:5.1f}: ' + '  '.join(f'Q={q:+d}: {pops[q]:.4f}' for q in pops))
print('   (Q=+2 -> Q=-1 transitions = Umklapp: only Q mod 3 is conserved)')
# (ii) orientation-reversing trio swap 1<->4, 2<->6, 3<->5
sw_rev = [3, 5, 4, 0, 2, 1]
Srev = Pmat(sw_rev)
Ssw = Pmat(sw)
print('orientation-keeping swap maps Q123 -> Q456:', np.allclose(Ssw @ Q1 @ Ssw.conj().T, Q2))
print('orientation-reversing swap maps Q123 -> -Q456:', np.allclose(Srev @ Q1 @ Srev.conj().T, -Q2))
print('transposition P12 maps Q123 -> -Q123:', np.allclose(P01 @ Q1 @ P01, -Q1))

# ---------------------------------------------------------------- Q123 is not one-body
section('1(d). Q123 is not a sum of one-body operators (trio space, 64 states)')
def trio_perm_matrix(p):
    M = np.zeros((64, 64))
    for k, a in enumerate(itertools.product(range(4), repeat=3)):
        b = [0, 0, 0]
        for i in range(3):
            b[p[i]] = a[i]
        M[np.ravel_multi_index(b, (4, 4, 4)), k] = 1
    return M
Ct = trio_perm_matrix([1, 2, 0]) @ trio_perm_matrix([0, 1, 2])
# C = P12 P23 as site map
def pm(i, j):
    p = [0, 1, 2]; p[i], p[j] = p[j], p[i]; return trio_perm_matrix(p)
Ct = pm(0, 1) @ pm(1, 2)
Qt = (Ct - Ct.T) / (1j * np.sqrt(3))
print('Q on the trio: eigenvalues and multiplicities:',
      {int(round(k)): int(v) for k, v in zip(*np.unique(np.round(np.linalg.eigvalsh(Qt), 6), return_counts=True))})
one_body = []
I4 = np.eye(4)
for i in range(3):
    for h in hermitian_basis():
        ops = [I4, I4, I4]
        ops[i] = h
        one_body.append(np.kron(np.kron(ops[0], ops[1]), ops[2]))
Mob = np.array([o.ravel() for o in one_body]).T
coef, *_ = np.linalg.lstsq(Mob, Qt.ravel(), rcond=None)
resid = np.linalg.norm(Mob @ coef - Qt.ravel()) / np.linalg.norm(Qt)
print('relative residual of best one-body fit to Q123:', resid)
