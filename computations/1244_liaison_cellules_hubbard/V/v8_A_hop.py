"""A hops from one m cell into a neighbouring m cell (note p.13): virtual cell j with A_i, A_j, B_j,
energy H_c(A_i,B_j) + H_c(A_j,B_j) (additive rule); cell i keeps B_i alone (energy 0).
Distinct energies reached and their weights, by Lanczos from a random combination of the reached vectors
(one Ritz value per distinct reached eigenvalue). Note: 37 distinct energies, first 1.816422204 J_c."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1244/V")
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from libcell_sp import *

out = []; p = out.append
S6 = Space(6); I6 = sp.identity(S6.dim, format='csr')
H6 = Hpair(S6, (0, 1, 2), (3, 4, 5))
QA, QB = S6.Q(S6.cyc(0, 1, 2)), S6.Q(S6.cyc(3, 4, 5))
Hp = H6.astype(complex) + 6 * ((QA - I6) @ (QA - I6)) + 6 * ((QB - I6) @ (QB - I6))
w, v = spl.eigsh(Hp.tocsr(), k=1, which='SA', tol=1e-12)
M = v[:, 0].reshape(64, 64)
S9 = Space(9)
Hv = (Hpair(S9, (0, 1, 2), (6, 7, 8)) + Hpair(S9, (3, 4, 5), (6, 7, 8))).tocsr()   # A_i, A_j, B_j
rng = np.random.default_rng(1)
# reached vectors: for each B_i state beta: sum_alpha m[alpha,beta] |alpha> (x) |m_j>
c = rng.normal(size=64) + 1j * rng.normal(size=64)
vec = np.einsum('ab,b,gd->agd', M, c, M).reshape(-1)
# weights of the reached spectral measure need all beta: accumulate measure over beta separately
def lanczos(v0, nmax=120):
    V = [v0 / np.linalg.norm(v0)]; al = []; be = []
    for k in range(nmax):
        wv = Hv @ V[-1]
        a = np.vdot(V[-1], wv).real; al.append(a)
        wv = wv - a * V[-1] - (be[-1] * V[-2] if be else 0)
        for u in V:
            wv -= np.vdot(u, wv) * u
        b = np.linalg.norm(wv)
        if b < 1e-9:
            break
        be.append(b); V.append(wv / b)
    T = np.diag(al) + np.diag(be[:len(al) - 1], 1) + np.diag(be[:len(al) - 1], -1)
    e, U = np.linalg.eigh(T)
    return e, np.abs(U[0])**2, len(al)
e, wts, n = lanczos(vec)
keep = wts > 1e-12
p(f"Lanczos closed after {n} steps; distinct energies reached (weight > 1e-12): {keep.sum()}")
p("energies (J_c) and weights: " + "; ".join(f"{x:.9f} ({y:.2e})" for x, y in zip(e[keep], wts[keep])))
open("v8_A_hop_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
