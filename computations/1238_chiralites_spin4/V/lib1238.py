"""Dossier 1238 - verifier V. Shared helpers: the five 4x4 gamma matrices of the four-state rotor
(same convention as dossier 1227/V/v1_four_states.py), Spin(5) generators, the chiral Spin(4) of the
rotor's own R^4 (axes 1..4) and generic helpers (Bloch vectors, quaternions, rotations).

Conventions
- Gamma_1..Gamma_5 hermitian, anticommuting, square to 1.  Rotor: M = S.Gamma with S = (d1,d2,d3,z) in R^4
  (d = slice-tangent part coupled to the field y, z along Gamma_4 = clock axis), H = (y^2+2D^2)/2 + D M.
- Spin(5) generators Sigma_ab = (i/4)[G_a, G_b] (a<b), 10 of them.
- Spin(4)_(5) = stabiliser of e5: Sigma_ab with a,b in {1..4}.  Chirality chi5 = +-G1 G2 G3 G4 (hermitian, = G5 up to sign).
  J_L^i = 1/2 (1/2 eps_ijk Sigma_jk + Sigma_i4),  J_R^i = 1/2 (1/2 eps_ijk Sigma_jk - Sigma_i4).
"""
import numpy as np

sx = np.array([[0, 1], [1, 0]], complex)
sy = np.array([[0, -1j], [1j, 0]])
sz = np.diag([1., -1.]).astype(complex)
I2 = np.eye(2, dtype=complex)
I4 = np.eye(4, dtype=complex)
PAULI = [sx, sy, sz]
G = [np.kron(sx, sx), np.kron(sx, sy), np.kron(sx, sz), np.kron(sy, I2), np.kron(sz, I2)]  # Gamma_1..Gamma_5


def comm(a, b):
    return a @ b - b @ a


def Sig(a, b, Gam=G):
    """Spin generator for the plane (a,b), 0-based indices"""
    return 0.25j * comm(Gam[a], Gam[b])


EPS = np.zeros((3, 3, 3))
for (i, j, k) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
    EPS[i, j, k] = 1.0
    EPS[j, i, k] = -1.0


def JLR(axes=(0, 1, 2, 3), Gam=G):
    """chiral su(2) x su(2) of the Spin(4) rotating the four axes 'axes' (last one plays the role of '4')."""
    a1, a2, a3, a4 = axes
    sp = [a1, a2, a3]
    JL, JR = [], []
    for i in range(3):
        j, k = [x for x in range(3) if x != i]
        s = EPS[i, j, k]
        rot = s * Sig(sp[j], sp[k], Gam)          # (1/2) eps_ijk Sigma_jk summed over j,k = eps_ijk Sigma_jk (j<k)
        boost = Sig(sp[i], a4, Gam)
        JL.append(-0.5 * (rot + boost))       # overall sign: [J_i, J_j] = i eps_ijk J_k
        JR.append(-0.5 * (rot - boost))
    return JL, JR


def casimir(J):
    return sum(x @ x for x in J)


def bloch(chi):
    """Bloch unit vector of a 2-spinor"""
    chi = chi / np.linalg.norm(chi)
    return np.array([np.vdot(chi, p @ chi).real for p in PAULI])


def rot_axis_angle(axis, ang):
    axis = axis / np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * K @ K


def haar_su2(rng):
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    return q[0] * I2 + 1j * (q[1] * sx + q[2] * sy + q[3] * sz)


def rand_unit(rng, n=3):
    v = rng.normal(size=n)
    return v / np.linalg.norm(v)


def Gtilde(y):
    return y**3 - ((1 + 9 * y**2)**1.5 - 1) / 27


def ks_uniform(x, a, b):
    """Kolmogorov-Smirnov distance of sample x to U(a,b), and sqrt(n)*D"""
    x = np.sort((np.asarray(x) - a) / (b - a))
    n = len(x)
    i = np.arange(1, n + 1)
    D = max(np.max(i / n - x), np.max(x - (i - 1) / n))
    return D, np.sqrt(n) * D
