"""1280 — Cellule en onde p : diagonalisation exacte.

3 orbitales p (x, y, z) x spin 1/2 = 6 modes (Jordan-Wigner, m = 2*orbitale + spin).
Paire triplet : P_{mu i} = sum eps_{iab} M^mu_{ss'} c_{as} c_{bs'},  M^mu = (sigma_mu i sigma_y)^*
(le conjugué rend d vectoriel sous J = L + S).
H = - sum_{mu,i} w_i P^dag_{mu i} P_{mu i},  w = (1, 1, w_z),  w_z le long de la normale de l'horloge.

Sorties : E0(N), poids orbitaux, multiplet B et terme dipolaire de Leggett, U_min,
deux cellules (échange, saut de paire, fenêtre de U_N, passage vers la limite BCS).
"""
import numpy as np, scipy.sparse as sp

def ops(nm):
    I = sp.identity(2, format='csr'); Z = sp.diags([1., -1.]).tocsr()
    a = sp.csr_matrix(np.array([[0, 1], [0, 0]], float)); cs = []
    for m in range(nm):
        o = None
        for x in [Z] * m + [a] + [I] * (nm - m - 1):
            o = x if o is None else sp.kron(o, x, format='csr')
        cs.append(o)
    return cs

eps = np.zeros((3, 3, 3))
for (i, j, k), s in [((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)]:
    eps[i, j, k] = s
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1.]).astype(complex)]
isy = np.array([[0, 1], [-1, 0]], complex)

def pairs(cs, off=0):
    dim = cs[0].shape[0]; P = [[None] * 3 for _ in range(3)]
    for mu in range(3):
        M = (sig[mu] @ isy).conj()
        for i in range(3):
            o = sp.csr_matrix((dim, dim), dtype=complex)
            for a in range(3):
                for b in range(3):
                    if eps[i, a, b]:
                        for s in range(2):
                            for t in range(2):
                                if M[s, t] != 0:
                                    o = o + eps[i, a, b] * M[s, t] * (cs[off + 2 * a + s] @ cs[off + 2 * b + t])
            P[mu][i] = o
    return P

def spin(cs, off=0):
    return [sum(0.5 * sig[k][s, t] * (cs[off + 2 * a + s].T @ cs[off + 2 * a + t])
                for a in range(3) for s in range(2) for t in range(2) if sig[k][s, t] != 0) for k in range(3)]

def orb(cs, off=0):
    return [sum(-1j * eps[k, a, b] * (cs[off + 2 * a + s].T @ cs[off + 2 * b + s])
                for a in range(3) for b in range(3) for s in range(2) if eps[k, a, b]) for k in range(3)]

def une_cellule():
    cs = ops(6); P = pairs(cs)
    nd = np.real(sum(c.T @ c for c in cs).diagonal()).round().astype(int)
    PP = [[P[m][i].conj().T @ P[m][i] for i in range(3)] for m in range(3)]
    H = lambda w: -sum(w[i] * PP[m][i] for m in range(3) for i in range(3))
    blk = lambda O, N: O[np.where(nd == N)[0]][:, np.where(nd == N)[0]].toarray()
    print("E0(N) et poids orbitaux à N = 4")
    for wz in (1.0, 1.3, 1.6, 2.0, 3.0):
        E = [np.linalg.eigvalsh(blk(H([1, 1, wz]), N))[0] for N in range(7)]
        e, v = np.linalg.eigh(blk(H([1, 1, wz]), 4)); g = v[:, np.isclose(e, e[0])]
        W = [np.real(np.trace(g.conj().T @ blk(sum(PP[m][i] for m in range(3)), 4) @ g)) for i in range(3)]
        Umin = max(-(E[2 + k] + E[2 - k] - 2 * E[2]) / k**2 for k in (1, 2))
        print(f"  w_z={wz}: E={np.round(E, 3)}, deg4={g.shape[1]}, poids={np.round(np.array(W) / sum(W), 4)}, U_min(N0=2)={Umin:.3f}")
    # terme dipolaire de Leggett
    L, S = orb(cs), spin(cs); J = [L[k] + S[k] for k in range(3)]
    Tr = sum(P[i][i] for i in range(3))
    HD = Tr.conj().T @ Tr + sum(P[i][m].conj().T @ P[m][i] for m in range(3) for i in range(3)) \
        - (2 / 3) * sum(PP[m][i] for m in range(3) for i in range(3))
    print("  max|[J, H_D]| =", float(max(abs(Jk @ HD - HD @ Jk).max() for Jk in J)))
    e, v = np.linalg.eigh(blk(H([1, 1, 1]), 4)); g = v[:, np.isclose(e, e[0])]
    J2 = g.conj().T @ blk(sum(j @ j for j in J), 4) @ g
    ed, vd = np.linalg.eigh(g.conj().T @ blk(HD, 4) @ g)
    for lev in np.unique(ed.round(6)):
        sub = vd[:, np.isclose(ed, lev, atol=1e-6)]
        print(f"  phase B, niveau dipolaire {lev:+.4f} : deg {sub.shape[1]}, J(J+1)={np.linalg.eigvalsh(sub.conj().T @ J2 @ sub).round(3)}")
    e, v = np.linalg.eigh(blk(H([1, 1, 2.0]), 2)); g = v[:, np.isclose(e, e[0])]
    print("  polaire N=2 : niveaux dipolaires", np.linalg.eigvalsh(g.conj().T @ blk(HD, 2) @ g).round(4))

def deux_cellules(wz=2.0):
    cs = ops(12); P1, P2 = pairs(cs, 0), pairs(cs, 6)
    N1 = sum(cs[m].T @ cs[m] for m in range(6)); N2 = sum(cs[m].T @ cs[m] for m in range(6, 12))
    nd = np.real((N1 + N2).diagonal()).round().astype(int); ix = np.where(nd == 4)[0]
    B = lambda O: O[ix][:, ix].toarray(); I4 = sp.identity(4096)
    w = [1, 1, wz]
    H0 = B(-sum(w[i] * (P1[m][i].conj().T @ P1[m][i] + P2[m][i].conj().T @ P2[m][i]) for m in range(3) for i in range(3)))
    U2 = B((N1 - 2 * I4) @ (N1 - 2 * I4) + (N2 - 2 * I4) @ (N2 - 2 * I4)) / 2
    hop = lambda tv: B(sum(-tv[a] * (cs[2 * a + s].T @ cs[6 + 2 * a + s] + cs[6 + 2 * a + s].T @ cs[2 * a + s]) for a in range(3) for s in range(2)))
    C12 = B(sum(P1[m][i].conj().T @ P2[m][i] for m in range(3) for i in range(3))); C12 = (C12 + C12.conj().T) / 2
    W1 = B(sum(P1[m][i].conj().T @ P1[m][i] for m in range(3) for i in range(3)))
    geo = {'normale': lambda t: [-t / 4, -t / 4, t], 'tranche': lambda t: [t, -t / 4, -t / 4]}  # Slater-Koster pi = -sigma/4
    Uc = 2 * wz
    def stats(U, tv):
        e, v = np.linalg.eigh(H0 + U * U2 + hop(tv)); d = np.isclose(e, e[0], rtol=0, atol=1e-9).sum(); g = v[:, :d]
        ev = lambda O: np.real(np.trace(g.conj().T @ O @ g)) / d
        return abs(ev(C12)) / ev(W1)
    from scipy.optimize import brentq
    print("Deux cellules, une paire chacune : demi-largeur de la fenêtre cohérente de U_N")
    for gname, gf in geo.items():
        for t in (0.2, 0.5, 1.0, 2.0):
            dh = brentq(lambda dU: stats(Uc + dU, gf(t)) - 0.5, 1e-6, 50, xtol=1e-6)
            print(f"  {gname}: t/w={t}: |C|/W à Uc = {stats(Uc, gf(t)):.3f}, dU_1/2 = {dh:.4f}, dU_1/2/t^2 = {dh / t**2:.4f}")

if __name__ == '__main__':
    une_cellule()
    deux_cellules()
