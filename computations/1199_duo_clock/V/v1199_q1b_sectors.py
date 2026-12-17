"""Q1(b) complement: does a general trio Hamiltonian mix (3,3) with (2,2,1,1) in each charge sector?"""
import itertools
import numpy as np
from v1199_common import *
rng = np.random.default_rng(11)
B, _, _ = singlet_basis()
r = B.shape[1]
def Pmat(p):
    return restrict(B, lambda psi: apply_perm(psi, p))
T = sum(Pmat(perm_swap(i, j)) for i in range(NS) for j in range(i + 1, NS))
evT, UT = np.linalg.eigh((T + T.conj().T) / 2)
P33 = UT[:, np.abs(evT - 3) < 1e-6]
C1 = Pmat(cycle(0, 1, 2)); C2 = Pmat(cycle(3, 4, 5))
Q1 = (C1 - C1.conj().T) / (1j * np.sqrt(3)); Q2 = (C2 - C2.conj().T) / (1j * np.sqrt(3))
S = Pmat([3, 4, 5, 0, 1, 2])
c1, c2, sw = cycle(0, 1, 2), cycle(3, 4, 5), [3, 4, 5, 0, 1, 2]
group, frontier = set(), [tuple(range(NS))]
while frontier:
    g = frontier.pop()
    if g in group: continue
    group.add(g)
    for h in (c1, c2, sw): frontier.append(tuple(compose(list(g), h)))
R = {p: Pmat(list(p)) for p in group}
def gavg(M): return sum(R[p] @ M @ R[p].conj().T for p in group) / len(group)
A = Q1 + np.pi * Q2
evA, UA = np.linalg.eigh(A)
# Z2 parity of the two (0,0) states and of the two (+1,+1) states
for (q1, q2) in ((0, 0), (1, 1), (-1, -1)):
    Us = UA[:, np.abs(evA - (q1 + np.pi * q2)) < 1e-6]
    w = np.linalg.eigvalsh(Us.conj().T @ P33 @ P33.conj().T @ Us)
    print(f'sector ({q1:+d},{q2:+d}): dim {Us.shape[1]}, eigenvalues of the (3,3) projector inside: {np.round(w,6)}')
    if q1 == q2:
        s = Us.conj().T @ S @ Us
        print('   trio-swap Z2 inside the sector, eigenvalues:', np.round(np.linalg.eigvals(s), 6))
        # parities of the (3,3) and (2,2,1,1) components
        V33 = Us @ np.linalg.eigh(Us.conj().T @ P33 @ P33.conj().T @ Us)[1]
        for k in range(Us.shape[1]):
            v = V33[:, k]
            print(f'   state {k}: (3,3) weight {np.linalg.norm(P33.conj().T @ v)**2:.3f}, <Z2> = {(v.conj() @ S @ v).real:+.3f}')
print('\nrandom (Z3xZ3)xZ2-averaged Hamiltonians: (3,3) weight of eigenstates per sector')
for trial in range(3):
    X = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
    H = gavg(X + X.conj().T)
    for (q1, q2) in ((0, 0), (1, 1)):
        Us = UA[:, np.abs(evA - (q1 + np.pi * q2)) < 1e-6]
        e, u = np.linalg.eigh(Us.conj().T @ H @ Us)
        ws = [np.linalg.norm(P33.conj().T @ (Us @ u[:, k])) ** 2 for k in range(len(e))]
        print(f'  trial {trial} sector ({q1:+d},{q2:+d}): weights in (3,3) = {np.round(ws, 4)}')
