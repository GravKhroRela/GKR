"""Q2: static uniform dielectric susceptibility of the filled Dirac sea of the 'octet'
h(p) = M G0 + b sum_j sin p_j Gj  (4x4 Clifford, spectrum +-E, two-fold degenerate),
lattice units d = hbar = c = 1, unit charge, b = 2t = 1 unless stated.

Definition: Delta E / V = -(1/2) chi_vac * Efield^2 at second order (interband transitions).
chi_vac = int_BZ d^3k/(2pi)^3  g_xx(k) / E(k),   g_xx = quantum metric of the filled pair
        = int_BZ d^3k/(2pi)^3  |d_x nhat|^2 / (2E),   nhat = (M, b sin k)/E
        = int_BZ d^3k/(2pi)^3  b^2 cos^2 k_x (M^2 + b^2 (s_y^2 + s_z^2)) / (2 E^5).
Induced Hamiltonian coupling (flux fixed by Gauss, no bare term): energy density D^2/(2 chi),
so g_ind^2 = 1/chi (Heaviside-Lorentz, hbar=c=1), g_ind^2/4pi = 1/(4 pi chi),
stiffness per link J = (g^2/2)(hbar c/d) = (g^2/2) b = t/chi.
Three independent evaluations: (1) pyramid/log quadrature of the closed formula,
(2) brute-force BZ grid of the same formula + explicit matrix check of the metric,
(3) finite-q density response Pi(q)/q^2 with explicit 4x4 Clifford matrices,
(4) open slab along x (position operator, explicit lattice Hamiltonian) at fixed k_perp.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss

out = []


def P(s):
    print(s)
    out.append(s)


# ---------- explicit Clifford matrices (Dirac representation) ----------
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex)
sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
G0 = np.kron(sz, s0)
G = [np.kron(sx, sx), np.kron(sx, sy), np.kron(sx, sz)]
Gs = [G0] + G
for a in range(4):
    for c in range(4):
        ac = Gs[a] @ Gs[c] + Gs[c] @ Gs[a]
        assert np.allclose(ac, 2 * np.eye(4) * (a == c))


def hmat(k, M, b=1.0):
    return M * G0 + b * sum(np.sin(k[j]) * G[j] for j in range(3))


# ---------- (1) closed formula, pyramid + log-radial Gauss-Legendre ----------
def f_int(kx, ky, kz, M, b=1.0):
    sx2, sy2, sz2 = np.sin(kx) ** 2, np.sin(ky) ** 2, np.sin(kz) ** 2
    E2 = M * M + b * b * (sx2 + sy2 + sz2)
    return b * b * np.cos(kx) ** 2 * (M * M + b * b * (sy2 + sz2)) / (2 * E2 ** 2.5)


xa, wa = leggauss(48)
xa = 0.5 * (xa + 1); wa = 0.5 * wa
xu, wu = leggauss(24)


def chi_quad(M, b=1.0):
    # integrand is even and symmetric under k -> pi - k in each direction:
    # BZ = 64 copies of [0, pi/2]^3 ; chi = 64/(2pi)^3 * int_cube = 8/pi^3 int_cube
    rmax = np.pi / 2
    rmin = min(M, 1.0) * 1e-7
    umin, umax = np.log(rmin), np.log(rmax)
    npan = int(np.ceil((umax - umin) / 0.5))
    edges = np.linspace(umin, umax, npan + 1)
    U = []; W = []
    for i in range(npan):
        a, c = edges[i], edges[i + 1]
        U.append(0.5 * (c - a) * xu + 0.5 * (c + a)); W.append(0.5 * (c - a) * wu)
    U = np.concatenate(U); W = np.concatenate(W)
    r = np.exp(U)
    A, B = np.meshgrid(xa, xa, indexing="ij")
    WA = np.outer(wa, wa)
    total = 0.0
    for ax in range(3):  # which coordinate is the largest
        acc = 0.0
        for ri, wi in zip(r, W):
            k_main = ri
            k1 = ri * A; k2 = ri * B
            if ax == 0:
                val = f_int(k_main, k1, k2, M, b)
            elif ax == 1:
                val = f_int(k1, k_main, k2, M, b)
            else:
                val = f_int(k1, k2, k_main, M, b)
            acc += wi * ri ** 3 * np.sum(WA * val)  # dr = r du, jacobian r^2
        total += acc
    return 8 / np.pi ** 3 * total


# ---------- (2) brute-force grid + matrix check of the metric ----------
def chi_grid(M, N=160, b=1.0):
    k = (np.arange(N) + 0.5) * 2 * np.pi / N - np.pi
    KX, KY, KZ = np.meshgrid(k, k, k, indexing="ij")
    return np.mean(f_int(KX, KY, KZ, M, b))


def metric_matrix_check(M, k, b=1.0, h=1e-5):
    # g_xx from explicit eigenvectors: sum_{n occ, m unocc} |<m|d_x n>|^2 = (1/2) Tr[(d_x P_-)^2]
    def Pm(kk):
        e, v = np.linalg.eigh(hmat(kk, M, b))
        return v[:, :2] @ v[:, :2].conj().T
    kp = np.array(k, float); km = kp.copy(); kp[0] += h; km[0] -= h
    dP = (Pm(kp) - Pm(km)) / (2 * h)
    g = 0.5 * np.trace(dP @ dP).real
    E = np.sqrt(M ** 2 + b ** 2 * np.sum(np.sin(k) ** 2))
    return g / E, f_int(*k, M, b)


# ---------- (3) finite-q density response ----------
def chi_q(M, q, N=48, b=1.0):
    k = (np.arange(N) + 0.5) * 2 * np.pi / N - np.pi
    tot = 0.0
    for kx in k:
        for ky in k:
            for kz in k:
                e1, v1 = np.linalg.eigh(hmat((kx, ky, kz), M, b))
                e2, v2 = np.linalg.eigh(hmat((kx + q, ky, kz), M, b))
                ov = v2[:, 2:].conj().T @ v1[:, :2]  # <m, k+q | n, k>
                den = e2[2:, None] - e1[None, :2]
                tot += np.sum(np.abs(ov) ** 2 / den)
    S = tot / N ** 3
    return 2 * S / q ** 2


# ---------- (4) open slab along x ----------
def chi_slab(M, ky, kz, L, b=1.0):
    onsite = M * G0 + b * np.sin(ky) * G[1] + b * np.sin(kz) * G[2]
    A = (b / 2j) * G[0]
    H = np.zeros((4 * L, 4 * L), complex)
    for j in range(L):
        H[4 * j:4 * j + 4, 4 * j:4 * j + 4] = onsite
        if j + 1 < L:
            H[4 * j:4 * j + 4, 4 * (j + 1):4 * (j + 1) + 4] = A
            H[4 * (j + 1):4 * (j + 1) + 4, 4 * j:4 * j + 4] = A.conj().T
    e, v = np.linalg.eigh(H)
    X = np.repeat(np.arange(L) - (L - 1) / 2, 4)
    nocc = 2 * L
    Xmn = v[:, nocc:].conj().T @ (X[:, None] * v[:, :nocc])
    den = e[nocc:, None] - e[None, :nocc]
    return 2 * np.sum(np.abs(Xmn) ** 2 / den)  # = -d^2 E0 / dEfield^2


def chi_1d(M, ky, kz, b=1.0, N=20000):
    kx = (np.arange(N) + 0.5) * 2 * np.pi / N - np.pi
    return np.mean(f_int(kx, ky, kz, M, b))


# ======================= runs =======================
P("Q2 - vacuum dielectric susceptibility chi_vac of the octet Dirac sea (b = 1, d = 1)")
P("check of the closed metric formula against explicit eigenvectors (g_xx/E vs integrand f):")
rng = np.random.default_rng(1)
for M in [0.1, 1.0]:
    for _ in range(3):
        k = rng.uniform(-np.pi, np.pi, 3)
        a, c = metric_matrix_check(M, k)
        P(f"  M={M}: g_xx/E (eigenvectors) = {a:.10f}   integrand f = {c:.10f}")

P("check (1) quadrature vs (2) brute grid:")
for M in [0.3, 1.0, 3.0]:
    P(f"  M={M}: quad = {chi_quad(M):.8f}   grid N=160 = {chi_grid(M):.8f}")

P("check (3) finite-q density response Pi(q)/q^2 -> chi (N=48 grid, M=1):")
for q in [0.2, 0.1, 0.05]:
    P(f"  q={q}: chi(q) = {chi_q(1.0, q):.6f}")
P(f"  grid N=48 value of the q->0 formula: {chi_grid(1.0, N=48):.6f}")

P("check (4) open slab along x, fixed k_perp, chi per site from L-differences:")
for (M, ky, kz) in [(0.5, 0.3, 0.7), (1.0, 0.0, 0.0), (0.2, 1.1, 0.4)]:
    c1 = chi_slab(M, ky, kz, 120); c2 = chi_slab(M, ky, kz, 240)
    P(f"  M={M}, ky={ky}, kz={kz}: slab (L=240-120) = {(c2-c1)/120:.8f}   bulk formula = {chi_1d(M, ky, kz):.8f}")

P("")
P("Table: chi_vac(M/b), stiffness J = t/chi, g_ind^2/4pi = 1/(4 pi chi), n_eff = d ln J / d ln M")
A_log = 8 / (6 * np.pi ** 2)
P(f"  expected small-M slope: 8 Dirac cones x 1/(6 pi^2) = {A_log:.6f} per ln(b/M)")
Ms = np.logspace(-6, 1, 29)
chis = np.array([chi_quad(M) for M in Ms])
lnchi = np.log(chis); lnM = np.log(Ms)
neff = -np.gradient(lnchi, lnM)
P(f"  {'M/b':>9} {'chi_vac':>12} {'J/t':>12} {'g2/4pi':>12} {'n_eff':>8} {'chi-A ln(b/M)':>14} {'chi*4M^3/b^2':>12}")
for M, c, n in zip(Ms, chis, neff):
    P(f"  {M:9.2e} {c:12.6e} {1/c:12.6e} {1/(4*np.pi*c):12.6e} {n:8.4f} {c - A_log*np.log(1/M):14.8f} {c*4*M**3:12.6f}")
# fit small-M constant
sel = Ms < 1e-3
C = np.mean(chis[sel] - A_log * np.log(1 / Ms[sel]))
P(f"  small-M fit: chi = {A_log:.6f} ln(b/M) + C, C = {C:.6f}")
# where n_eff = 2
from scipy.optimize import brentq
def neff_at(M, h=1e-3):
    return -(np.log(chi_quad(M * np.exp(h))) - np.log(chi_quad(M * np.exp(-h)))) / (2 * h)
M2 = brentq(lambda M: neff_at(M) - 2.0, 0.1, 5.0, xtol=1e-6)
P(f"  n_eff = 2 only at M/b = {M2:.4f} (M/t = {2*M2:.4f}); n_eff -> 0 as 1/ln(b/M) for M<<b, -> 3 for M>>b")
P(f"  check n_eff vs 1/ln(b/M) at M=1e-6: n_eff={neff_at(1e-6):.5f}, A/chi = {A_log/chi_quad(1e-6):.5f}")

txt = "\n".join(out)
open("/home/claude/gkr/dossier_1202/V/q2_vacuum_susceptibility_output.txt", "w").write(txt + "\n")
