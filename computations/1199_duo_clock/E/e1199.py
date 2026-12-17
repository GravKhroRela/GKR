"""Dossier 1199 / E: the duo's clock. Six 4-state rotors, trios 123 | 456.

Spin(5) singlets from the 15 perfect matchings of Omega pairs (Omega_ab = J_ab), cycle charges
Q123 = (C - C^dag)/(i sqrt 3), C = P12 P23 (and Q456), two-body invariants SWAP_ij and |Omega><Omega|_ij.
"""
import itertools
import numpy as np

J = np.zeros((4, 4))
J[0, 3], J[3, 0], J[1, 2], J[2, 1] = 1.0, -1.0, -1.0, 1.0
D = 4 ** 6


def matchings(sites=(0, 1, 2, 3, 4, 5)):
    if not sites:
        yield []
        return
    a = sites[0]
    for k in range(1, len(sites)):
        b = sites[k]
        rest = sites[1:k] + sites[k + 1:]
        for m in matchings(rest):
            yield [(a, b)] + m


def matching_state(m):
    letters = "abcdef"
    subs = ",".join(letters[a] + letters[b] for a, b in m)
    return np.einsum(subs + "->" + letters, J, J, J).reshape(D)


def perm_apply(vec, perm):
    """(P psi)[i_0..i_5] = psi[i_perm^-1...]: move the content of site k to site perm[k]."""
    t = vec.reshape((4,) * 6)
    axes = np.argsort(perm)
    return np.transpose(t, axes).reshape(D)


def swap(vec, i, j):
    p = list(range(6))
    p[i], p[j] = j, i
    return perm_apply(vec, p)


def omega_proj(vec, i, j):
    """|Omega><Omega|_ij / <Omega|Omega> acting on sites i, j."""
    t = np.moveaxis(vec.reshape((4,) * 6), (i, j), (0, 1)).reshape(16, -1)
    w = J.reshape(16)
    w = w / np.linalg.norm(w)
    t = np.outer(w, w.conj() @ t)
    return np.moveaxis(t.reshape((4,) * 6), (0, 1), (i, j)).reshape(D)


def cycle(vec, a, b, c):
    """C = P_ab P_bc."""
    return swap(swap(vec, b, c), a, b)


def singlet_basis():
    S = np.array([matching_state(m) for m in matchings()]).T  # D x 15
    U, s, _ = np.linalg.svd(S, full_matrices=False)
    r = int(np.sum(s > 1e-10 * s[0]))
    return U[:, :r], s


def restrict(basis, op):
    return basis.conj().T @ np.array([op(basis[:, k]) for k in range(basis.shape[1])]).T


INTRA = [(0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5)]
INTER = [(i, j) for i in (0, 1, 2) for j in (3, 4, 5)]
ALL = INTRA + INTER


def two_body_sum(basis, pairs, kind):
    f = swap if kind == "swap" else omega_proj
    return restrict(basis, lambda v: sum(f(v, i, j) for i, j in pairs))


def sp4_generator(rng):
    S = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    S = S + S.T
    return np.linalg.solve(J, S)  # J X symmetric  <=>  X^T J + J X = 0


def collective(vec, X):
    t = vec.reshape((4,) * 6)
    out = np.zeros_like(t, dtype=complex)
    for k in range(6):
        out += np.moveaxis(np.tensordot(X, t, axes=([1], [k])), 0, k)
    return out.reshape(D)
