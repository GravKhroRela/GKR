"""Q1: content of a trio (64 states) under S3, U(4), SU(2)_sigma x SU(2)_tau and Sp(4)."""
import numpy as np
from common import *

N = 3
P12, P23, P13 = transposition(0, 1, N), transposition(1, 2, N), transposition(0, 2, N)
C = P12 @ P23
assert np.allclose(np.linalg.matrix_power(C, 3), np.eye(64))
S3 = {'e': np.eye(64), 'P12': P12, 'P23': P23, 'P13': P13, 'C': C, 'C2': C @ C}
# S3 isotypic projectors via characters
chi = {'triv': dict(e=1, P12=1, P23=1, P13=1, C=1, C2=1),
       'mixed': dict(e=2, P12=0, P23=0, P13=0, C=-1, C2=-1),
       'sign': dict(e=1, P12=-1, P23=-1, P13=-1, C=1, C2=1)}
dim = dict(triv=1, mixed=2, sign=1)
Proj = {r: dim[r] / 6 * sum(chi[r][g] * S3[g] for g in S3) for r in chi}
assert np.allclose(sum(Proj.values()), np.eye(64))

Ssum = [collective(s, N) for s in SPIN]
Tsum = [collective(t, N) for t in ISO]
S2 = casimir(Ssum)
T2 = casimir(Tsum)
GEN = [collective(x, N) for x in SO5]
Csp = casimir(GEN) / 4.0   # normalisation: spinor 4 -> 5/2
# so(5) Casimir check on two sites
G2 = [collective(x, 2) for x in SO5]
print('two-site Casimir spectrum (norm /4):', sorted(set(np.round(np.linalg.eigvalsh(casimir(G2) / 4), 6))))
K = P12 + P23 + P13


def content(P, label):
    r = int(round(np.trace(P).real))
    w, V = np.linalg.eigh(P)
    V = V[:, w > 0.5]
    out = {}
    # joint diagonalisation of S2, T2, Csp restricted to subspace (all commute with S3 projectors)
    H = V.conj().T @ (S2 + 10 * T2 + 100 * Csp) @ V
    e, U = np.linalg.eigh(H)
    W = V @ U
    for k in range(W.shape[1]):
        v = W[:, k]
        s2 = (v.conj() @ S2 @ v).real
        t2 = (v.conj() @ T2 @ v).real
        cs = (v.conj() @ Csp @ v).real
        S = (-1 + np.sqrt(1 + 4 * s2)) / 2
        T = (-1 + np.sqrt(1 + 4 * t2)) / 2
        key = (round(S, 3), round(T, 3), round(cs, 3))
        out[key] = out.get(key, 0) + 1
    print(f'{label}: dim {r}')
    for key in sorted(out):
        print(f'   S={key[0]}, I={key[1]}, C2[Sp4]={key[2]} : {out[key]} states')
    return out


print('\n=== decomposition of the 64 states ===')
for r in Proj:
    content(Proj[r], r)
print('\nK = sum of transpositions eigenvalues per sector:',
      {r: round((np.trace(K @ Proj[r]) / np.trace(Proj[r])).real, 6) for r in Proj})
print('C (3-cycle) eigenvalues on mixed:', np.round(np.linalg.eigvals(C @ Proj['mixed'])[np.abs(np.linalg.eigvals(C @ Proj['mixed'])) > .5][:4], 4))
# Sp(4) content: Casimir values (5/2 -> 4, 15/2 -> 16, 21/2 -> 20)
print('Sp4 Casimir spectrum on full trio:', {round(x, 3): int(c) for x, c in zip(*np.unique(np.round(np.linalg.eigvalsh(Csp), 6), return_counts=True))})
np.save('tmp/q1_projs.npy', np.array([Proj['triv'], Proj['mixed'], Proj['sign']]))
