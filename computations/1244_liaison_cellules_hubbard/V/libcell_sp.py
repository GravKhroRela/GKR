"""Sparse construction of the author's six-rotor cell Hamiltonian (H_cell_auteur.tex), and of
additive multi-trio cells. Rotor basis (|00>,|01>,|10>,|11>) = 0..3; |Omega> = (|0,3>-|1,2>+|2,1>-|3,0>)/2.
Operators compose right to left. Units J_c."""
import numpy as np
import scipy.sparse as sp
from itertools import combinations

D = 4
OMEGA = np.zeros((4, 4)); OMEGA[0, 3] = 0.5; OMEGA[1, 2] = -0.5; OMEGA[2, 1] = 0.5; OMEGA[3, 0] = -0.5
OMV = OMEGA.reshape(-1)                      # component (alpha, beta) at 4 alpha + beta


class Space:
    def __init__(self, n):
        self.n = n
        self.dim = D**n
        self.digits = np.array(np.unravel_index(np.arange(self.dim), (D,) * n)).T   # (dim, n), site 0 most significant

    def index(self, digs):
        return np.ravel_multi_index(digs.T, (D,) * self.n)

    def swap(self, i, j):
        d = self.digits.copy(); d[:, [i, j]] = d[:, [j, i]]
        return sp.csr_matrix((np.ones(self.dim), (self.index(d), np.arange(self.dim))), shape=(self.dim, self.dim))

    def cyc(self, i, j, k):
        """X = P_ij P_jk (right to left)"""
        return self.swap(i, j) @ self.swap(j, k)

    def proj_omega(self, i, j):
        """Pi_ij = |Omega><Omega|_ij (x) identity"""
        rows, cols, vals = [], [], []
        d = self.digits
        amp_in = OMV[d[:, i] * 4 + d[:, j]]          # <Omega|ab> (real)
        nz = np.nonzero(amp_in)[0]
        for (al, be), w in ((divmod(q, 4), OMV[q]) for q in np.nonzero(OMV)[0]):
            dd = d[nz].copy(); dd[:, i] = al; dd[:, j] = be
            rows.append(self.index(dd)); cols.append(nz); vals.append(w * amp_in[nz])
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.dim, self.dim))

    def Q2(self, X):
        I = sp.identity(self.dim, format='csr')
        return (2 * I - X - X.T) / 3

    def Q(self, X):
        return (X - X.T) / (1j * np.sqrt(3))


def Hpair(S, a, b, parts=('intraA', 'intraB', 'mixed'), const=True):
    """author's H_c on trios at sites a (A) and b (B) of space S; parts allows switching blocks off."""
    I = sp.identity(S.dim, format='csr')
    H = sp.csr_matrix((S.dim, S.dim))
    if const:
        H = H + (4.5 + 1 / 45) * I
    for i, j in combinations(list(a) + list(b), 2):
        kind = 'intraA' if (i in a and j in a) else 'intraB' if (i in b and j in b) else 'mixed'
        if kind in parts:
            H = H - S.proj_omega(i, j)
    XA, XB = S.cyc(*a), S.cyc(*b)
    if 'intraA' in parts:
        H = H - (XA + XA.T) / 45
    if 'intraB' in parts:
        H = H - (XB + XB.T) / 45
    if 'mixed' in parts:
        D9 = sp.csr_matrix((S.dim, S.dim))
        for j in range(3):
            for k in range(3):
                D9 = D9 + S.swap(a[j], b[k]) @ S.swap(a[(j + 1) % 3], b[(k + 1) % 3])
        H = H + D9 / 45
    return H.tocsr()


def Hpair_charges(S, a, b):
    """second writing: (18 I - L4)/4 + (D9 - 3I + 3 Q_A^2 + 3 Q_B^2)/45"""
    I = sp.identity(S.dim, format='csr')
    L4 = 4 * sum(S.proj_omega(i, j) for i, j in combinations(list(a) + list(b), 2))
    D9 = sum(S.swap(a[j], b[k]) @ S.swap(a[(j + 1) % 3], b[(k + 1) % 3]) for j in range(3) for k in range(3))
    return ((18 * I - L4) / 4 + (D9 - 3 * I + 3 * S.Q2(S.cyc(*a)) + 3 * S.Q2(S.cyc(*b))) / 45).tocsr()
