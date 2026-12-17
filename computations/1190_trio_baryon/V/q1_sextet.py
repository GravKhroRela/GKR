"""Q1: sextet (4096 states), neutral state n0, reduced density matrix of trio 123."""
import itertools
import numpy as np
from common import *

J = symplectic_form()[0]
J = J / np.abs(J).max()                      # = tau_x (x) i sigma_y
assert np.allclose(J, np.kron(sx, 1j * sy))
Omega = J / np.linalg.norm(J)                # two-site singlet |Omega> = sum_ab J_ab |a b>

# --- check Omega is the unique so(5) singlet of two sites
G2 = [collective(x, 2) for x in SO5]
ns = np.linalg.svd(np.vstack(G2))[1]
print('two-site singlets (zero modes):', int(np.sum(ns < 1e-10)))
print('Omega annihilated:', max(np.linalg.norm(g @ Omega.flatten()) for g in G2) < 1e-12)

# --- matchings of 6 sites
def matching_state(pairs, sign_twist=None):
    # pairs: list of (i,j); state = prod Omega_{a_i a_j}
    letters = 'abcdef'
    sub = ','.join(letters[i] + letters[j] for i, j in pairs)
    return np.einsum(sub + '->' + letters, *([J] * 3))

all_match = []
def matchings(lst):
    if not lst:
        yield []
        return
    a = lst[0]
    for k in range(1, len(lst)):
        b = lst[k]
        rest = lst[1:k] + lst[k + 1:]
        for m in matchings(rest):
            yield [(a, b)] + m
M = list(matchings(list(range(6))))
print('number of matchings:', len(M))
Mvec = np.array([matching_state(m).flatten() for m in M])
print('rank of matching states = dim Sp(4) singlets in 4^6:', np.linalg.matrix_rank(Mvec, tol=1e-9))

# --- n0: sum of six crossed pairings (unsigned), and the signed variant
crossed = [[(0, 3 + p[0]), (1, 3 + p[1]), (2, 3 + p[2])] for p in itertools.permutations(range(3))]
def parity(p):
    return np.linalg.det(np.eye(3)[list(p)])
n0 = sum(matching_state(m) for m in crossed)
n0s = sum(parity(p) * matching_state(m) for p, m in zip(itertools.permutations(range(3)), crossed))
n0 /= np.linalg.norm(n0)
n0s /= np.linalg.norm(n0s)

def apply_perm_tensor(psi, i, j):
    return np.swapaxes(psi, i, j)

def K_on(psi, sites):
    return sum(apply_perm_tensor(psi, i, j) for i, j in itertools.combinations(sites, 2))

def cyc(psi, a, b, c):
    # C = P_ab P_bc
    return apply_perm_tensor(apply_perm_tensor(psi, b, c), a, b)

def gen_norm(psi):
    v = psi.flatten()
    mx = 0
    for x in SO5:
        out = sum(np.einsum('ab,' + 'abcdef'[:i] + 'b' + 'abcdef'[i + 1:] + '->' + 'abcdef'[:i] + 'a' + 'abcdef'[i + 1:],
                            x, psi.reshape([4] * 6)) if False else 0 for i in range(1))
    return None

GEN6 = None
def collective_apply(x, psi):
    out = np.zeros_like(psi)
    for i in range(6):
        out += np.moveaxis(np.tensordot(x, psi, axes=([1], [i])), 0, i)
    return out

for name, st in [('n0 (unsigned)', n0), ('n0 signed', n0s)]:
    print(f'\n--- {name}')
    print('  max |X_coll psi| over so(5):', max(np.linalg.norm(collective_apply(x, st)) for x in SO5))
    print('  C123 psi = psi:', np.allclose(cyc(st, 0, 1, 2), st), '  C456 psi = psi:', np.allclose(cyc(st, 3, 4, 5), st))
    print('  P12 eigen:', np.round(np.vdot(st, apply_perm_tensor(st, 0, 1)).real, 6))
    k6 = np.vdot(st, K_on(st, range(6))).real
    print('  <K6> (content sum; (3,3) -> 3, (2,2,1,1) -> -5):', round(k6, 6),
          '  eigen:', np.allclose(K_on(st, range(6)), k6 * st))
    # reduced density matrix of trio 123
    m = st.reshape(64, 64)
    rho = m @ m.conj().T
    print('  trace rho:', round(np.trace(rho).real, 10))
    P = np.load('tmp/q1_projs.npy')
    for lab, p in zip(['triv(20)', 'mixed', 'sign(4bar)'], P):
        print(f'  weight in {lab}: {np.trace(p @ rho).real:.6f}')
    ev = np.linalg.eigvalsh(rho)
    print('  rank of rho:', int(np.sum(ev > 1e-12)), ' distinct eigenvalues:', sorted(set(np.round(ev[ev > 1e-12], 8))))
    Ssum = [collective(s, 3) for s in SPIN]
    S2 = casimir(Ssum)
    Tsum = [collective(t, 3) for t in ISO]
    T2 = casimir(Tsum)
    for lab, s2, t2 in [('(1/2,1/2) N', .75, .75), ('(3/2,3/2) Delta', 3.75, 3.75)]:
        # projector on S2=s2 and T2=t2 within the trio
        ws, Vs = np.linalg.eigh(S2); PS = Vs[:, np.abs(ws - s2) < 1e-8] @ Vs[:, np.abs(ws - s2) < 1e-8].conj().T
        wt, Vt = np.linalg.eigh(T2); PT = Vt[:, np.abs(wt - t2) < 1e-8] @ Vt[:, np.abs(wt - t2) < 1e-8].conj().T
        print(f'  weight (S,I)={lab}: {np.trace(PS @ PT @ rho).real:.6f}')
    # total spin / isospin of the sextet
    S6 = [collective(s, 6) for s in SPIN] if False else None
    def coll_sq(ops):
        v = [collective_apply(o, st) for o in ops]
        return sum(np.vdot(x, x).real for x in v)
    print('  <S_tot^2> =', round(coll_sq(SPIN), 6), '  <I_tot^2> =', round(coll_sq(ISO), 6))
    np.save('tmp/' + ('n0' if 'unsigned' in name else 'n0s') + '.npy', st)

# --- singlet space structure: Q123 = Q456 = 0 subspace and (3,3) isotypic part
B = np.linalg.qr(Mvec.T)[0][:, :14] if False else None
U, s, Vh = np.linalg.svd(Mvec.T, full_matrices=False)
Bs = U[:, s > 1e-9]                      # orthonormal basis of the 14 singlets
def op_in_singlets(f):
    cols = [f(Bs[:, k].reshape([4] * 6)).flatten() for k in range(Bs.shape[1])]
    return Bs.conj().T @ np.array(cols).T
K6 = op_in_singlets(lambda p: K_on(p, range(6)))
C123 = op_in_singlets(lambda p: cyc(p, 0, 1, 2))
C456 = op_in_singlets(lambda p: cyc(p, 3, 4, 5))
print('\nK6 spectrum on the 14 singlets:', dict(zip(*np.unique(np.round(np.linalg.eigvalsh((K6 + K6.conj().T) / 2), 6), return_counts=True))))
Q0 = (np.eye(len(C123)) + C123 + C123 @ C123) / 3 @ (np.eye(len(C456)) + C456 + C456 @ C456) / 3
print('dim{Q123=Q456=0} among singlets:', int(round(np.trace(Q0).real)))
w, V = np.linalg.eigh((K6 + K6.conj().T) / 2)
P33 = V[:, np.abs(w - 3) < 1e-6] @ V[:, np.abs(w - 3) < 1e-6].conj().T
print('dim (3,3) singlets:', int(round(np.trace(P33).real)), '; dim (3,3) & Q123=Q456=0:', int(round(np.trace(P33 @ Q0 @ P33).real)))
