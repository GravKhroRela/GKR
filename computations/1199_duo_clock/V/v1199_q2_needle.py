"""Q2: where is the needle? Stationarity of (+1,+1), uniform internal fields, and the
sense of rotation of a condensate locked by L_TPsi (dossier 1199, verifier V)."""
import itertools
import numpy as np
import scipy.linalg as sla
from v1199_common import *

np.set_printoptions(precision=6, suppress=True, linewidth=140)
rng = np.random.default_rng(7)


def section(t):
    print('\n' + '=' * 78 + '\n' + t + '\n' + '=' * 78)


gens, vecs = split_u4()
B, _, _ = singlet_basis()
r = B.shape[1]
N = 4 ** NS

# ------------------------------------------------ full-space operators (dense, built once)
def build(op_apply, dtype=float):
    out = np.zeros((N, N), dtype=dtype)
    chunk = 512
    for s in range(0, N, chunk):
        e = min(N, s + chunk)
        I = np.zeros((N, e - s), dtype=dtype)
        I[np.arange(s, e), np.arange(e - s)] = 1
        out[:, s:e] = op_apply(I.reshape((4,) * NS + (e - s,))).reshape(N, e - s)
    return out

def perm_op(p):
    return lambda psi: apply_perm(psi, p)

def two_op(op4, i, j):
    return lambda psi: apply_2site(psi, op4, i, j)

trio1, trio2 = [(0, 1), (0, 2), (1, 2)], [(3, 4), (3, 5), (4, 5)]
print('building full-space Hamiltonian pieces (4096 x 4096) ...')
intra_sw = sum(build(perm_op(perm_swap(i, j))) for i, j in trio1 + trio2)
intra_po = sum(build(two_op(POMEGA, i, j)) for i, j in trio1 + trio2)
inter_sw = sum(build(perm_op(perm_swap(i, j))) for i in range(3) for j in range(3, 6))
inter_po = sum(build(two_op(POMEGA, i, j)) for i in range(3) for j in range(3, 6))
C1 = build(perm_op(cycle(0, 1, 2)))
C2 = build(perm_op(cycle(3, 4, 5)))
Q1 = (C1 - C1.T) / (1j * np.sqrt(3))
Q2 = (C2 - C2.T) / (1j * np.sqrt(3))
QQ = (Q1 @ Q2).real
P01 = build(perm_op(perm_swap(0, 1)))
P12 = build(perm_op(perm_swap(1, 2)))
P34 = build(perm_op(perm_swap(3, 4)))
P45 = build(perm_op(perm_swap(4, 5)))
PO01 = build(two_op(POMEGA, 0, 1))
PO34 = build(two_op(POMEGA, 3, 4))

def z3avg(M, C):
    return (M + C @ M @ C.T + C @ C @ M @ (C @ C).T) / 3
A3 = PO01 @ P12
A3b = PO34 @ P45
three_body = z3avg(A3 + A3.T, C1) + z3avg(A3b + A3b.T, C2)
H_real = (0.7 * intra_sw - 1.3 * intra_po + 0.31 * inter_sw - 0.47 * inter_po
          + 0.23 * (C1 + C1.T + C2 + C2.T) + 0.19 * three_body + 0.11 * QQ)
chiral = 1j * (C1 - C1.T) + 1j * (C2 - C2.T)
H_chiral = H_real + 0.05 * chiral
print('H_real symmetric:', np.allclose(H_real, H_real.T))
del intra_sw, intra_po, inter_sw, inter_po, P01, P12, P34, P45, PO01, PO34, A3, A3b, three_body, QQ

# singlet-sector labels
def singlet_states(H):
    Hs = B.T @ H @ B
    Q1s = B.T @ Q1 @ B
    Q2s = B.T @ Q2 @ B
    A = Q1s + np.pi * Q2s
    evA, UA = np.linalg.eigh(A)
    out = []
    for q1 in (-1, 0, 1):
        for q2 in (-1, 0, 1):
            sel = np.abs(evA - (q1 + np.pi * q2)) < 1e-6
            if not sel.any():
                continue
            Us = UA[:, sel]
            e, u = np.linalg.eigh(Us.conj().T @ Hs @ Us)
            for k in range(len(e)):
                out.append((e[k], q1, q2, B @ (Us @ u[:, k])))
    out.sort(key=lambda x: x[0])
    return out

# ------------------------------------------------ 2(a) stationarity
section('2(a). Is (+1,+1) stationary? what rotates?')
for name, H in (('real H', H_real), ('chiral H', H_chiral)):
    st = singlet_states(H)
    # check that singlet eigenvectors are exact eigenvectors of the full H
    worst = max(np.linalg.norm(H @ v - e * v) for e, _, _, v in st)
    pp = [s for s in st if (s[1], s[2]) == (1, 1)][0]
    mm = [s for s in st if (s[1], s[2]) == (-1, -1)][0]
    print(f'{name}: singlet eigenvectors are exact full-space eigenvectors (max residual {worst:.1e})')
    print(f'   lowest (+1,+1): E = {pp[0]:+.6f} ; lowest (-1,-1): E = {mm[0]:+.6f} ; splitting = {pp[0]-mm[0]:+.6f}')
    ev, U = np.linalg.eigh(H)
    def evolve(psi, t):
        return U @ (np.exp(-1j * ev * t) * (U.conj().T @ psi))
    circ = 1j * (C1 - C1.T)  # chiral 'circulation' of trio 123
    for lab, psi0 in (('(+1,+1)', pp[3].astype(complex)),
                      ('[(+1,+1)+(-1,-1)]/sqrt2', (pp[3] + mm[3]).astype(complex) / np.sqrt(2))):
        vals = []
        for t in (0, 5, 10, 20, 40):
            p = evolve(psi0, t)
            vals.append(((p.conj() @ (Q1 + Q2) @ p).real, (p.conj() @ circ @ p).real,
                         abs(p.conj() @ psi0) ** 2))
        print(f'   {lab:26s} <Q123+Q456>(t) = ' + ' '.join(f'{v[0]:+.4f}' for v in vals)
              + ' | <i(C1-C1^dag)>(t) = ' + ' '.join(f'{v[1]:+.4f}' for v in vals)
              + ' | survival = ' + ' '.join(f'{v[2]:.4f}' for v in vals))

# ------------------------------------------------ 2(b) uniform internal field
section('2(b). Uniform internal field: identity + collective sp(4), and the 5-vector part')
def collective(op):
    out = np.zeros((N, N), dtype=complex)
    for i in range(NS):
        out = out + build(lambda psi, i=i: apply_1site(psi, op, i), dtype=complex)
    return out

Xgen = sum(rng.normal() * g for g in gens)  # random Hermitian generator
Gcol = collective(Xgen)
print('|[H_real, G_coll]| =', np.abs(H_real @ Gcol - Gcol @ H_real).max(),
      ' |[H_chiral, G_coll]| =', np.abs(H_chiral @ Gcol - Gcol @ H_chiral).max())
c_id = 0.37
for name, H in (('real H', H_real), ('chiral H', H_chiral)):
    st = singlet_states(H)
    Hf = H + Gcol + NS * c_id * np.eye(N)  # c*1 on every site
    worst = 0
    for e, q1, q2, v in st:
        worst = max(worst, np.linalg.norm(Hf @ v - (e + 6 * c_id) * v))
    print(f'{name}: every singlet eigenvector of H is an eigenvector of H + G_coll + c*1 with E + 6c; '
          f'max residual {worst:.1e}')

# 5-vector field (not a generator): real direction diag(1,-1,-1,1)/2
Gam = np.diag([1., -1., -1., 1.]) / 2
assert np.allclose(Gam.T @ J - J @ Gam, 0)
Vf = collective(Gam).real
print('first order: max |<s|V|s>| over singlets =',
      max(abs(v @ Vf @ v) for _, _, _, v in singlet_states(H_real)))
ev0, U0 = np.linalg.eigh(H_real)
st = singlet_states(H_real)
print('second-order shifts under V = eps * sum_i Gamma_i (Gamma = diag(1,-1,-1,1)/2), real H:')
for eps in (1e-3, 2e-3):
    ev1, U1 = np.linalg.eigh(H_real + eps * Vf)
    rows = []
    for e, q1, q2, v in st:
        ov = np.abs(U1.T @ v) ** 2
        k = np.argmax(ov)
        rows.append((q1, q2, e, (ev1[k] - e) / eps ** 2, ov[k]))
    print(f'  eps = {eps}:')
    for q1, q2, e, b, o in rows:
        print(f'     ({q1:+d},{q2:+d}) E0 = {e:+.5f}   dE/eps^2 = {b:+.4f}   overlap = {o:.4f}')
# exact second-order perturbation theory, with degenerate-subspace handling via resolvent
print('second-order coefficient by resolvent (exact PT, real H):')
for e, q1, q2, v in st:
    w = Vf @ v
    mask = np.abs(ev0 - e) > 1e-8
    c = U0.T @ w
    e2 = -np.sum(np.abs(c[mask]) ** 2 / (ev0[mask] - e))
    print(f'     ({q1:+d},{q2:+d}) E0 = {e:+.5f}   E2/eps^2 = {e2:+.4f}')

# ------------------------------------------------ 2(c) sense of rotation of a locked condensate
section('2(c). L_Psi + L_TPsi at k = 0: the two senses of rotation (units c = lambda_C = 1)')
# Psi = x + i y ; L = 1/2 (1+g)(xd^2+yd^2) - g Q (y xd - x yd) - 1/2 (1 - g Q^2)(x^2+y^2)
def modes(g, Q):
    # equations of motion: (1+g) xdd - 2 g Q yd ... solve via first-order form
    # L = 1/2 (1+g) v^2 - gQ (y xd - x yd) - 1/2 k r^2 ; k = 1 - gQ^2
    k = 1 - g * Q ** 2
    # EOM: (1+g) xdd - gQ yd - gQ yd ... derive: d/dt dL/dxd = (1+g) xdd - gQ yd ; dL/dx = gQ yd - k x
    # => (1+g) xdd - 2 gQ yd + k x = 0 ; similarly (1+g) ydd + 2 gQ xd + k y = 0
    M = np.array([[0, 0, 1, 0], [0, 0, 0, 1],
                  [-k / (1 + g), 0, 0, 2 * g * Q / (1 + g)],
                  [0, -k / (1 + g), -2 * g * Q / (1 + g), 0]])
    w = np.linalg.eigvals(M)
    return np.sort(w.imag)

def energy_per_charge(g, Q, omega):
    # circular orbit x = cos(omega t), y = -sin(omega t)  <=> Psi ~ exp(-i omega t)
    k = 1 - g * Q ** 2
    E = 0.5 * ((1 + g) * omega ** 2 + k)
    Nc = -((1 + g) * omega - g * Q)  # x p_y - y p_x
    return E, Nc

for g in (0.1, 1e-7):
    Q = 1.0
    w = modes(g, Q)
    wpos = w[w > 0]
    print(f'gamma = {g:g}, Q_T = 1: normal-mode frequencies |omega| = {np.unique(np.round(np.abs(w), 12))}')
    for om in (1.0, -(1 - g) / (1 + g)):
        E, Nc = energy_per_charge(g, Q, om)
        print(f'    Psi ~ exp(-i omega t), omega = {om:+.10f}: energy/|charge| = {E/abs(Nc):.10f}, charge sign = {np.sign(Nc):+.0f}')
    print(f'    relative splitting of rest energy per quantum between the two senses: '
          f'{1 - (1 - g)/(1 + g):.3e}  (2 gamma/(1+gamma) = {2*g/(1+g):.3e})')
