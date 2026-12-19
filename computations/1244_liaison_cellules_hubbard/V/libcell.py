"""Six-rotor cell Hamiltonian given by the author (H_cell_auteur.md), built exactly on 4^6 = 4096 states.
H_c/J_c = 9/2 I - sum_{i<j} |Omega_ij><Omega_ij| + (D9 + I - A - A^dag - B - B^dag)/45,
A = P12 P23, B = P45 P56, D9 = sum_{j,k} P_{a_j b_k} P_{a_{j+1} b_{k+1}}, a = (1,2,3), b = (4,5,6) mod 3.
Omega = 1/2 vec(tau_x (x) i sigma_y). Rotors are numbered 1..6 here, 0..5 in code."""
import numpy as np
from itertools import combinations

D = 4
NS = 6
DIM = D**NS
tx = np.array([[0, 1], [1, 0]], float)
isy = np.array([[0, 1], [-1, 0]], float)
OM = 0.5 * np.kron(tx, isy).reshape(-1, order='F')     # vec = column stacking
PROJ = np.outer(OM, OM).reshape(4, 4, 4, 4)              # (a', b', a, b): rotor i index a, rotor j index b

_idx = np.arange(DIM).reshape((D,) * NS)


def perm_matrix(perm):
    """operator permuting rotor positions: new state at site perm[s] takes old site s content."""
    newidx = np.transpose(_idx, np.argsort(perm)).ravel()
    M = np.zeros((DIM, DIM))
    M[newidx, np.arange(DIM)] = 1.0
    return M


def swap(i, j):
    p = list(range(NS)); p[i], p[j] = p[j], p[i]
    return perm_matrix(p)


def two_site(op4, i, j):
    """embed a two-rotor operator op4[a',b',a,b] on rotors i, j (0-based)."""
    M = np.eye(DIM).reshape((D,) * NS + (DIM,))
    M = np.tensordot(op4, M, axes=([2, 3], [i, j]))          # new axes a', b' in front
    M = np.moveaxis(M, [0, 1], [i, j])
    return M.reshape(DIM, DIM)


def build(sites_A=(0, 1, 2), sites_B=(3, 4, 5), parts=('intraA', 'intraB', 'mixed'), const=True):
    a, b = sites_A, sites_B
    H = np.zeros((DIM, DIM))
    I = np.eye(DIM)
    PA = swap(a[0], a[1]) @ swap(a[1], a[2])
    PB = swap(b[0], b[1]) @ swap(b[1], b[2])
    if const:
        H += (4.5 + 1 / 45) * I
    for (i, j) in combinations(range(6), 2):
        kind = 'intraA' if (i in a and j in a) else 'intraB' if (i in b and j in b) else 'mixed'
        if kind in parts:
            H -= two_site(PROJ, i, j)
    if 'intraA' in parts:
        H -= (PA + PA.T) / 45
    if 'intraB' in parts:
        H -= (PB + PB.T) / 45
    if 'mixed' in parts:
        D9 = np.zeros((DIM, DIM))
        for j in range(3):
            for k in range(3):
                D9 += swap(a[j], b[k]) @ swap(a[(j + 1) % 3], b[(k + 1) % 3])
        H += D9 / 45
    return H, PA, PB
