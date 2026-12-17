"""Q4(c): does a 'confinement' term in the charge (permutation) sector lift the small gaps of the
uniform field sum_i H_Delta in the neutral (Q = 0) sector?  Trio, 64 states."""
import numpy as np
from common import *

N = 3
P12, P23, P13 = transposition(0, 1, N), transposition(1, 2, N), transposition(0, 2, N)
C = P12 @ P23
K = P12 + P23 + P13
I64 = np.eye(64)
Q2op = (2 * I64 - C - C.conj().T) / 3
PQ0 = (I64 + C + C @ C) / 3
Ptriv = np.load('tmp/q1_projs.npy')[0]
S2 = casimir([collective(s, N) for s in SPIN])
Csp = casimir([collective(x, N) for x in SO5]) / 4

def HDelta(y, Dl, Es=1.0):
    yv = np.array(y, float)
    return Es * ((yv @ yv / 2 + Dl ** 2) * I4 - Dl * (sum(yv[i] * G[i] for i in range(3)) + Dl * G[3]))

def levels(H, P, n=6):
    w, V = np.linalg.eigh(P)
    B = V[:, w > .5]
    e = np.linalg.eigvalsh(B.conj().T @ H @ B)
    return np.unique(np.round(e, 9))[:n]

for y, Dl in [((0, 0, 0.3), 0.01), ((0, 0, 0.01), 0.05)]:
    Hf = collective(HDelta(y, Dl), N)
    print(f'\ny={y}, Delta={Dl}: single-site gap = {2 * Dl * np.sqrt(np.dot(y, y) + Dl**2):.6g}')
    ref20 = levels(Hf, Ptriv)
    print('  sum H_Delta, levels in 20       :', ref20)
    for lab, V in [('+3J Q^2 (J=1)', 3 * Q2op), ('-J K (J=1)', -K), ('+Casimir Sp4', Csp), ('+J_s S^2 (J_s=0.01)', 0.01 * S2)]:
        lv = levels(Hf + V, PQ0)
        lv20 = levels(Hf + V, Ptriv) if not lab.startswith('+J_s') else None
        shift = None
        if lv20 is not None:
            d = lv20 - lv20[0]
            print(f'  {lab:22s}: Q=0 levels {lv[:4]} | gaps inside 20 = {np.round(d[:4], 9)} (ref {np.round(ref20[:4] - ref20[0], 9)})')
        else:
            w, Vv = np.linalg.eigh(Ptriv); B = Vv[:, w > .5]
            e = np.linalg.eigvalsh(B.conj().T @ (Hf + V) @ B)
            print(f'  {lab:22s}: levels inside 20 (projected) = {np.round(e[:8], 6)}')
