"""As v8, with the two A trios of the virtual cell antisymmetrised / symmetrised under the exchange of the
whole trios (A_i <-> A_j = P_03 P_14 P_25), as identical fermions (or bosons) would require."""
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
Hv = (Hpair(S9, (0, 1, 2), (6, 7, 8)) + Hpair(S9, (3, 4, 5), (6, 7, 8))).tocsr()
X = S9.swap(0, 3) @ S9.swap(1, 4) @ S9.swap(2, 5)
rng = np.random.default_rng(2)
c = rng.normal(size=64) + 1j * rng.normal(size=64)
vec0 = np.einsum('ab,b,gd->agd', M, c, M).reshape(-1)


def lanczos(v0, nmax=400):
    V = [v0 / np.linalg.norm(v0)]; al = []; be = []
    for k in range(nmax):
        wv = Hv @ V[-1]
        a = np.vdot(V[-1], wv).real; al.append(a)
        wv = wv - a * V[-1] - (be[-1] * V[-2] if be else 0)
        for _ in range(2):
            for u in V:
                wv -= np.vdot(u, wv) * u
        b = np.linalg.norm(wv)
        if b < 1e-8:
            break
        be.append(b); V.append(wv / b)
    T = np.diag(al) + np.diag(be[:len(al) - 1], 1) + np.diag(be[:len(al) - 1], -1)
    e, U = np.linalg.eigh(T)
    return e, np.abs(U[0])**2, len(al), b
for lab, sgn in (("antisymmetric", -1), ("symmetric", +1)):
    vv = (vec0 + sgn * (X @ vec0)) / 2
    nrm = np.linalg.norm(vv) / np.linalg.norm(vec0)
    e, wts, n, blast = lanczos(vv)
    keep = wts > 1e-10
    p(f"{lab}: norm fraction {nrm**2:.4f}; Lanczos steps {n} (last beta {blast:.1e}); distinct energies with weight > 1e-10: {keep.sum()}")
    p("   first: " + "; ".join(f"{x:.9f} ({y:.2e})" for x, y in list(zip(e[keep], wts[keep]))[:6]))
open("v8b_A_hop_antisym_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
