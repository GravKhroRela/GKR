"""Dossier 1202 / E: vacuum susceptibility of the octet Dirac sea (units d = hbar c = 1, b = 1).
chi(M) = int d^3p/(2pi)^3 cos^2 px (1 - sin^2 px / E^2) / (2 E^3), E^2 = M^2 + sum sin^2 pj.
Checked against direct diagonalisation with explicit Clifford matrices."""
import numpy as np

S0 = np.eye(2)
SX = np.array([[0, 1], [1, 0]])
SY = np.array([[0, -1j], [1j, 0]])
SZ = np.diag([1.0, -1.0])
GAM = [np.kron(SZ, S0), np.kron(SX, SX), np.kron(SX, SY), np.kron(SX, SZ)]


def chi_direct(M, N=24, b=1.0):
    ps = (np.arange(N) + 0.5) * 2 * np.pi / N
    tot = 0.0
    for px in ps:
        for py in ps:
            for pz in ps:
                h = M * GAM[0] + b * (np.sin(px) * GAM[1] + np.sin(py) * GAM[2] + np.sin(pz) * GAM[3])
                w, U = np.linalg.eigh(h)
                dh = U.conj().T @ (b * np.cos(px) * GAM[1]) @ U
                for v in (0, 1):
                    for c in (2, 3):
                        tot += 2 * abs(dh[c, v]) ** 2 / (w[c] - w[v]) ** 3
    return tot / N ** 3


def chi_fast(M, N):
    ps = (np.arange(N) + 0.5) * 2 * np.pi / N
    s2 = np.sin(ps) ** 2
    c2 = np.cos(ps) ** 2
    syz = s2[:, None] + s2[None, :]
    tot = 0.0
    for i in range(N):
        E2 = M * M + s2[i] + syz
        tot += np.sum(c2[i] * (1 - s2[i] / E2) / (2 * E2 ** 1.5))
    return tot / N ** 3


if __name__ == "__main__":
    for M in [0.5, 1.0]:
        print(M, chi_direct(M), chi_fast(M, 24))
    A = 4 / (3 * np.pi ** 2)
    for M in [3.0, 1.0, 0.3, 0.1, 0.05, 0.02]:
        c = chi_fast(M, 800)
        print(M, c, c - A * np.log(1 / M))
