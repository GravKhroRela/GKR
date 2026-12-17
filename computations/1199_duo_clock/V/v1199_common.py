"""Common tools for dossier 1199 (verifier V).

Six 4-state rotors, (C^4)^{x6}. States are stored as arrays of shape (4,)*6 + (batch,).
Symplectic form J: J[0,3]=1, J[3,0]=-1, J[1,2]=-1, J[2,1]=1.
"""
import itertools
import numpy as np

NS = 6
D = 4
J = np.zeros((4, 4))
J[0, 3] = 1.0
J[3, 0] = -1.0
J[1, 2] = -1.0
J[2, 1] = 1.0


def hermitian_basis():
    """Real basis (16 elements) of 4x4 Hermitian matrices."""
    out = []
    for a in range(4):
        m = np.zeros((4, 4), complex)
        m[a, a] = 1
        out.append(m)
    for a in range(4):
        for b in range(a + 1, 4):
            m = np.zeros((4, 4), complex)
            m[a, b] = m[b, a] = 1
            out.append(m)
            m = np.zeros((4, 4), complex)
            m[a, b] = -1j
            m[b, a] = 1j
            out.append(m)
    return out


def split_u4():
    """Return (gens, vecs): Hermitian generators of usp(4,J) (X^T J + J X = 0)
    and the 5 traceless Hermitian 'vector' matrices (G^T J - J G = 0)."""
    hb = hermitian_basis()

    def lin(cond):
        rows = []
        for h in hb:
            c = cond(h)
            rows.append(np.concatenate([c.real.ravel(), c.imag.ravel()]))
        A = np.array(rows).T  # columns = basis elements
        u, s, vt = np.linalg.svd(A)
        null = vt[np.sum(s > 1e-10):]
        return [sum(c * h for c, h in zip(v, hb)) for v in null]

    gens = lin(lambda X: X.T @ J + J @ X)
    sym = lin(lambda X: X.T @ J - J @ X)
    # remove identity from sym, orthonormalise traceless part
    vecs = []
    for g in sym:
        g = g - np.trace(g) / 4 * np.eye(4)
        for v in vecs:
            g = g - np.trace(v.conj().T @ g) / np.trace(v.conj().T @ v) * v
        if np.linalg.norm(g) > 1e-8:
            vecs.append(g / np.linalg.norm(g))
    return gens, vecs


# ---------- operators acting on batched tensors ----------
def apply_perm(psi, perm):
    """(P psi)[a_0..a_5] = psi[a_{perm^-1}...]: the state on site i is moved to site perm[i]."""
    n = NS
    inv = np.argsort(perm)
    axes = list(inv) + [n]
    return np.transpose(psi, axes)


def apply_1site(psi, op, i):
    psi = np.moveaxis(psi, i, 0)
    out = np.tensordot(op, psi, axes=([1], [0]))
    return np.moveaxis(out, 0, i)


def apply_2site(psi, op4, i, j):
    """op4[a,b,c,d] = <ab|op|cd> on sites (i,j)."""
    psi = np.moveaxis(psi, (i, j), (0, 1))
    out = np.tensordot(op4, psi, axes=([2, 3], [0, 1]))
    return np.moveaxis(out, (0, 1), (i, j))


OMEGA = J.copy()  # Omega_ab = J_ab, norm^2 = 4
POMEGA = np.einsum('ab,cd->abcd', OMEGA, OMEGA) / 4.0  # |Omega><Omega| / <Omega|Omega>
SWAP4 = np.einsum('ad,bc->abcd', np.eye(4), np.eye(4))


def perm_swap(i, j):
    p = list(range(NS))
    p[i], p[j] = p[j], p[i]
    return p


def compose(p, q):
    """permutation (p o q): first q then p, as site maps."""
    return [p[q[k]] for k in range(NS)]


def cycle(a, b, c):
    """C = P_ab P_bc as an operator; returns site map."""
    return compose(perm_swap(a, b), perm_swap(b, c))


def matchings(sites):
    if not sites:
        yield []
        return
    a = sites[0]
    for k in range(1, len(sites)):
        b = sites[k]
        rest = sites[1:k] + sites[k + 1:]
        for m in matchings(rest):
            yield [(a, b)] + m


def singlet_vectors():
    vecs = []
    for m in matchings(list(range(NS))):
        letters = 'abcdef'
        sub = ','.join(letters[i] + letters[j] for i, j in m)
        v = np.einsum(sub + '->' + letters, *[OMEGA] * 3)
        vecs.append(v)
    return vecs  # 15 tensors


def singlet_basis():
    vecs = singlet_vectors()
    M = np.array([v.ravel() for v in vecs]).T  # 4096 x 15
    gram = M.T @ M
    u, s, vt = np.linalg.svd(M, full_matrices=False)
    r = int(np.sum(s > 1e-9 * s[0]))
    B = u[:, :r]
    return B, gram, s


def restrict(B, op_apply):
    """Matrix of an operator (given as function on batched tensors) in basis B (4096 x r)."""
    r = B.shape[1]
    psi = B.reshape((4,) * NS + (r,)).astype(complex)
    out = op_apply(psi).reshape(4 ** NS, r)
    return B.conj().T @ out


def full_matrix(op_apply):
    I = np.eye(4 ** NS).reshape((4,) * NS + (4 ** NS,))
    return op_apply(I).reshape(4 ** NS, 4 ** NS)
