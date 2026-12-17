"""Common objects for dossier 1190 (V). Site C^4 = tau (x) sigma, index a = 2*t + s."""
import itertools
import numpy as np

I2 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
I4 = np.eye(4, dtype=complex)

G = [np.kron(sx, s) for s in (sx, sy, sz)] + [np.kron(sz, I2), np.kron(sy, I2)]  # Gamma_1..5

# so(5) of the protocol: span{Gamma_A, i Gamma_A Gamma_B}, A,B = 1..4 (Hermitian basis)
SO5 = [G[A] for A in range(4)] + [1j * G[A] @ G[B] for A in range(4) for B in range(A + 1, 4)]
SPIN = [np.kron(I2, s) / 2 for s in (sx, sy, sz)]       # spin I (x) sigma/2
ISO = [np.kron(s, I2) / 2 for s in (sx, sy, sz)]        # isospin tau/2 (x) I


def symplectic_form():
    """Solve X^T J + J X = 0 for all X in SO5, J antisymmetric."""
    rows = []
    n = 4
    for X in SO5:
        M = np.kron(X.T, np.eye(n)) + np.kron(np.eye(n), X.T)  # acts on vec(J) (row-major: J X -> ...)
        rows.append(M)
    # do it directly: unknown J (16 entries); equation X^T J + J X = 0
    A = []
    for X in SO5:
        for i in range(n):
            for j in range(n):
                row = np.zeros(n * n, dtype=complex)
                # (X^T J)_{ij} = sum_k X_{ki} J_{kj};  (J X)_{ij} = sum_k J_{ik} X_{kj}
                for k in range(n):
                    row[k * n + j] += X[k, i]
                    row[i * n + k] += X[k, j]
                A.append(row)
    A = np.array(A)
    u, s, vh = np.linalg.svd(A)
    null = vh[np.abs(s) < 1e-10] if len(s) == n * n else None
    ns = vh[np.sum(s > 1e-10):]
    return [v.reshape(n, n) for v in ns.conj()]


def site_op(op, i, N):
    mats = [I4] * N
    mats[i] = op
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def collective(op, N):
    return sum(site_op(op, i, N) for i in range(N))


def perm_op(perm, N, d=4):
    """Operator P with P |a_0 ... a_{N-1}> = |b> where b_{perm[i]} = a_i (moves factor i to slot perm[i])."""
    D = d ** N
    P = np.zeros((D, D))
    for idx, a in enumerate(itertools.product(range(d), repeat=N)):
        b = [0] * N
        for i in range(N):
            b[perm[i]] = a[i]
        jdx = 0
        for x in b:
            jdx = jdx * d + x
        P[jdx, idx] = 1
    return P


def transposition(i, j, N):
    p = list(range(N))
    p[i], p[j] = j, i
    return perm_op(p, N)


def casimir(gens):
    return sum(g @ g for g in gens)
