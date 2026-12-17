"""Q2/Q4(c) on the sextet (4096 states): ground state of intra-trio exchange + Sp(4) Casimir,
effect of a hyperfine term J_s(S_123^2 + S_456^2), and commutation with the uniform field."""
import itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from common import *

N = 6
D = 4 ** N
n0 = np.load('tmp/n0.npy').flatten()
n0s = np.load('tmp/n0s.npy').flatten()

def site_sp(op, i):
    out = sp.identity(1, format='csr', dtype=complex)
    for k in range(N):
        out = sp.kron(out, sp.csr_matrix(op) if k == i else sp.identity(4, dtype=complex), format='csr')
    return out

def coll_sp(op, sites=range(N)):
    return sum(site_sp(op, i) for i in sites)

def transp_sp(i, j):
    idx = np.arange(D).reshape([4] * N)
    perm = np.swapaxes(idx, i, j).flatten()
    return sp.csr_matrix((np.ones(D), (np.arange(D), perm)), shape=(D, D))

GEN = [coll_sp(x) for x in SO5]
Ctot = sum(g @ g for g in GEN) / 4
K123 = sum(transp_sp(i, j) for i, j in itertools.combinations((0, 1, 2), 2))
K456 = sum(transp_sp(i, j) for i, j in itertools.combinations((3, 4, 5), 2))
S123 = [coll_sp(s, (0, 1, 2)) for s in SPIN]; S2_123 = sum(s @ s for s in S123)
S456 = [coll_sp(s, (3, 4, 5)) for s in SPIN]; S2_456 = sum(s @ s for s in S456)
T123 = [coll_sp(t, (0, 1, 2)) for t in ISO]; T2_123 = sum(t @ t for t in T123)

def low(H, k=6):
    w, V = sla.eigsh(H, k=k, which='SA', tol=1e-10)
    o = np.argsort(w)
    return w[o], V[:, o]

Jx, g = 1.0, 0.5
H1 = -Jx * (K123 + K456) + g * Ctot
w, V = low(H1)
print('H1 = -J(K123+K456) + g C2_tot, J=1, g=0.5: lowest levels', np.round(w, 6))
print('   |<n0|ground>|^2 =', round(abs(np.vdot(n0, V[:, 0])) ** 2, 8), '  expected E0 = -6J =', -6 * Jx)
for Js in [0.05, 0.2, 1.0]:
    H2 = H1 + Js * (S2_123 + S2_456)
    w2, V2 = low(H2)
    v = V2[:, 0]
    print(f'H2 = H1 + J_s(S123^2+S456^2), J_s={Js}: E0={w2[0]:.6f}, gap={w2[1]-w2[0]:.6f}, |<n0|g>|^2={abs(np.vdot(n0, v))**2:.6f},'
          f' <C2_tot>={np.vdot(v, Ctot @ v).real:.6f}, <S123^2>={np.vdot(v, S2_123 @ v).real:.4f},'
          f' <T123^2>={np.vdot(v, T2_123 @ v).real:.4f}')
print('<n0|S123^2|n0> =', round(np.vdot(n0, S2_123 @ n0).real, 6), ' (0.2*0.75 + 0.8*3.75 = 3.15)')
print('||(S123^2 - <.>) n0|| =', round(np.linalg.norm(S2_123 @ n0 - np.vdot(n0, S2_123 @ n0) * n0), 6), '(n0 not an eigenstate)')

# uniform field and commutation
def HDelta(y, Dl, Es=1.0):
    yv = np.array(y, float)
    return Es * ((yv @ yv / 2 + Dl ** 2) * I4 - Dl * (sum(yv[i] * G[i] for i in range(3)) + Dl * G[3]))
Hf = coll_sp(HDelta((0.1, 0.05, 0.2), 0.03))
def cn(A, B):
    return sla.norm(A @ B - B @ A)
print('\n[sum H_Delta, K123] =', cn(Hf, K123), ' [sum H_Delta, C2_tot] =', cn(Hf, Ctot), ' [sum H_Delta, S123^2] =', round(cn(Hf, S2_123), 6))
print('[S123^2, C2_tot] =', round(cn(S2_123, Ctot), 6), ' (hyperfine term breaks Sp(4))')
