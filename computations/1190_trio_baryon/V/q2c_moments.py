"""Q2(c): pure group-theory numbers of the 20 (SU(4) Wigner = spin x isospin), as in the SU(6) quark model."""
import numpy as np
from common import *
N = 3
Ptriv = np.load('tmp/q1_projs.npy')[0]
S = [collective(s, N) for s in SPIN]; T = [collective(t, N) for t in ISO]
S2 = casimir(S); T2 = casimir(T)
# charge-weighted magnetic moment mu = sum_i e_i sigma_z^i, e_i = 1/6 + tau_z^i / 2
mu = sum(site_op((I4 / 6 + np.kron(sz, I2) / 2) @ np.kron(I2, sz), i, N) for i in range(N))
def state(s2, t2, sz_, tz_):
    H = Ptriv @ (S2 + 7 * T2 + 31 * S[2] + 101 * T[2]) @ Ptriv + 1000 * (np.eye(64) - Ptriv)
    w, V = np.linalg.eigh(H)
    target = s2 + 7 * t2 + 31 * sz_ + 101 * tz_
    k = np.argmin(abs(w - target)); assert abs(w[k] - target) < 1e-8
    return V[:, k]
p = state(.75, .75, .5, .5); n = state(.75, .75, .5, -.5); dpp = state(3.75, 3.75, 1.5, 1.5)
mp, mn, md = [np.vdot(v, mu @ v).real for v in (p, n, dpp)]
print('mu_p =', round(mp, 6), ' mu_n =', round(mn, 6), ' mu_p/mu_n =', round(mp / mn, 6), ' mu_Delta++ / mu_p =', round(md / mp, 6))
SS = (S2 - 9 / 4 * np.eye(64)) / 2   # sum_{i<j} S_i.S_j
print('<sum S_i.S_j>: N =', round(np.vdot(p, SS @ p).real, 6), ' Delta =', round(np.vdot(dpp, SS @ dpp).real, 6))
