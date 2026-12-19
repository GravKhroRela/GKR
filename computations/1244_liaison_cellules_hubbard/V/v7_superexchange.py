"""Second-order exchange m f -> f m between two cells with A fixed (note p.4), from the author's H_c.
Rule (note p.4): each cell's energy = sum over B present of H_c(A, B); A alone = 0. Hopping -t moves a B trio
state intact (b^dag_{j beta} b_{i beta}). Initial |m>_i |f>_j (energy 1/5), final |f>_i |m>_j.
Order 1: B+ hops i->j, then B- hops j->i (virtual: A_i alone + cell j with A_j, B-, B+).
Order 2: B- hops j->i first, then B+ hops i->j (virtual: cell i with A_i, B+, B- + A_j alone).
Amplitude_k = -t^2 <final| T (H_v - E0)^-1 T |initial>; trio fermion signs are global for each order (both
orders exchange the two B), so K = |M1 + M2| / t^2 up to that common sign; |M1 - M2| also printed."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1244/V")
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from libcell_sp import *

out = []; p = out.append
S6 = Space(6); I6 = sp.identity(S6.dim, format='csr')
H6 = Hpair(S6, (0, 1, 2), (3, 4, 5))
QA, QB = S6.Q(S6.cyc(0, 1, 2)), S6.Q(S6.cyc(3, 4, 5))


def ground(qa, qb):
    Hp = H6.astype(complex) + 6 * ((QA - qa * I6) @ (QA - qa * I6)) + 6 * ((QB - qb * I6) @ (QB - qb * I6))
    w, v = spl.eigsh(Hp.tocsr(), k=2, which='SA', tol=1e-12)
    i = np.argmin(w.real)
    return w.real[i], w.real, v[:, i]

Em, wm, m = ground(1, 1); Ef, wf, f = ground(1, -1)
p(f"m: E = {Em:.8f} (next {np.sort(wm)[1]:.6f}) ; f: E = {Ef:.8f} (next {np.sort(wf)[1]:.6f})")
M = m.reshape(64, 64); F = f.reshape(64, 64)          # [A index, B index]
E0 = Em + Ef
S9 = Space(9)
Hv = Hpair(S9, (0, 1, 2), (3, 4, 5)) + Hpair(S9, (0, 1, 2), (6, 7, 8))   # cell with A, B(2nd), B(3rd)
Hv = (Hv - E0 * sp.identity(S9.dim, format='csr')).tocsr()


def solve(vec):
    x, info = spl.cg(Hv, vec, rtol=1e-12, maxiter=2000) if 'rtol' in spl.cg.__code__.co_varnames else spl.cg(Hv, vec, tol=1e-12, maxiter=2000)
    assert info == 0
    return x

# Order 1: cell j = (A_j=gamma, B-=beta', B+=beta) ; A_i = alpha spectator
amp1 = 0.0 + 0j
for al in range(64):
    v = np.einsum('b,gc->gcb', M[al, :], F).reshape(-1)          # sum m[al,b] f[g,c] |g,c,b>
    if np.abs(v).max() < 1e-14:
        continue
    x = solve(v.real) + 1j * solve(v.imag)
    X = x.reshape(64, 64, 64)                                     # [gamma, beta', beta]
    # T2 moves beta' to cell i: final cell i (alpha, beta'), cell j (gamma, beta); overlap f*[al,beta'] m*[gamma,beta]
    amp1 += np.einsum('c,gb,gcb->', F[al, :].conj(), M.conj(), X)
# Order 2: cell i = (A_i=alpha, B+=beta, B-=beta') ; A_j = gamma spectator
amp2 = 0.0 + 0j
for ga in range(64):
    v = np.einsum('c,ab->abc', F[ga, :], M).reshape(-1)          # sum f[ga,c] m[a,b] |a,b,c>
    if np.abs(v).max() < 1e-14:
        continue
    x = solve(v.real) + 1j * solve(v.imag)
    X = x.reshape(64, 64, 64)                                     # [alpha, beta, beta']
    # T moves beta (B+) to cell j: final cell i (alpha, beta') = f, cell j (gamma, beta) = m
    amp2 += np.einsum('ac,b,abc->', F.conj(), M[ga, :].conj(), X)
p(f"order 1: <fm|T R T|mf> = {amp1:.9f}")
p(f"order 2: <fm|T R T|mf> = {amp2:.9f}")
p(f"|M1 + M2| = {abs(amp1+amp2):.9f} ; |M1 - M2| = {abs(amp1-amp2):.9f} ; |M1| + |M2| = {abs(amp1)+abs(amp2):.9f}")
p(f"note p.4: K = 0.618448103 t^2/J_c")
open("v7_superexchange_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
