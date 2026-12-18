"""Dossier 1203 / E: Sakharov-type induced G from the octet Dirac sea on a lattice.

Units d = hbar c = 1, b = 1. h(p) = M G0 + b sum sin p_j Gj; real-space x-hopping H[x, x+1] = -(i b/2) G1 * w,
transverse momenta (py, pz) on site: b (sin py G2 + sin pz G3) * w_site. Static potential phi(x) = eps cos(k x).
Prescription A (lapse only): mass * N, links * N (averaged on x-links), N = 1 + phi.
Prescription B (weak-field metric): mass * N, links * N/a = (1 + phi)/(1 - phi) (averaged phi on x-links).
E_vac = sum of negative eigenvalues; Abar = (E_vac(eps) - E_vac(0)) / (V eps^2).
"""
import numpy as np

S0 = np.eye(2)
SX = np.array([[0, 1], [1, 0]], complex)
SY = np.array([[0, -1j], [1j, 0]])
SZ = np.diag([1.0, -1.0]).astype(complex)
G = [np.kron(SZ, S0), np.kron(SX, SX), np.kron(SX, SY), np.kron(SX, SZ)]


def weights(phi, presc):
    phil = 0.5 * (phi + np.roll(phi, -1))  # x-link midpoint
    if presc == "A":
        return 1 + phi, 1 + phil, 1 + phi
    if presc == "B":
        f = lambda u: (1 + u) / (1 - u)
        return 1 + phi, f(phil), f(phi)
    raise ValueError(presc)


def evac(M, phi, presc, Nt):
    L = len(phi)
    wm, wx, wt = weights(phi, presc)
    base = np.zeros((4 * L, 4 * L), complex)
    for x in range(L):
        base[4 * x:4 * x + 4, 4 * x:4 * x + 4] += M * wm[x] * G[0]
        y = (x + 1) % L
        blk = -0.5j * G[1] * wx[x]
        base[4 * x:4 * x + 4, 4 * y:4 * y + 4] += blk
        base[4 * y:4 * y + 4, 4 * x:4 * x + 4] += blk.conj().T
    ps = (np.arange(Nt) + 0.5) * 2 * np.pi / Nt
    D2 = np.zeros((4 * L, 4 * L), complex)
    D3 = np.zeros((4 * L, 4 * L), complex)
    for x in range(L):
        D2[4 * x:4 * x + 4, 4 * x:4 * x + 4] = G[2] * wt[x]
        D3[4 * x:4 * x + 4, 4 * x:4 * x + 4] = G[3] * wt[x]
    tot = 0.0
    for py in ps:
        for pz in ps:
            w = np.linalg.eigvalsh(base + np.sin(py) * D2 + np.sin(pz) * D3)
            tot += w[w < 0].sum()
    return tot


def abar(M, presc, L, Nt, n, eps):
    x = np.arange(L)
    k = 2 * np.pi * n / L
    phi = eps * np.cos(k * x)
    e0 = evac(M, 0 * phi, presc, Nt)
    e1 = evac(M, phi, presc, Nt)
    V = L * Nt * Nt
    return (e1 - e0) / (V * eps ** 2), k, e0 / V
