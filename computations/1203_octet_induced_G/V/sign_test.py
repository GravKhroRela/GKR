"""Check 4: sign convention test.
Part 1: Newtonian toy E[Phi] = sum [A (grad Phi)^2 + rho Phi] : stationary solution for A = +1, -1
        (planar sheet in 1D, and two point masses in 3D via FFT -> interaction energy vs r).
Part 2: full-zone static kernel c(k) = DeltaE/(V eps^2) along x for (A), (B mean), (B avgf).
Part 3: direct test with the lattice Dirac sea: x-chain (separated in py,pz), exact
        diagonalisation, Hessian of E_vac(phi) by finite differences, plus a mass sheet;
        stationary profile and curvature (minimum or maximum?).
"""
import numpy as np
from common import (vacuum_energy_chain, second_order_density, transverse_quarter_grid)

print("Part 1a: planar sheet, E = sum A (Phi_{x+1}-Phi_x)^2 + rho Phi, rho = sigma (delta_x0 - 1/L)")
L = 64
rho = -np.ones(L) / L
rho[0] += 1.0
for A in [+1.0, -1.0]:
    Lap = -2 * np.eye(L) + np.roll(np.eye(L), 1, 0) + np.roll(np.eye(L), -1, 0)
    Hs = -2 * A * Lap  # Hessian of the toy functional
    P = np.eye(L) - 1.0 / L  # zero-mean subspace
    phi = -np.linalg.pinv(P @ Hs @ P) @ rho
    ev = np.linalg.eigvalsh(P @ Hs @ P)
    print("  A=%+.0f : Phi(sheet)-Phi(far) = %+.4f ; Hessian eigenvalues in [%.3f, %.3f] -> %s ; "
          "test mass energy m*Phi lowest at sheet? %s"
          % (A, phi[0] - phi[L // 2], ev[1] if A > 0 else ev[0], ev[-1] if A > 0 else ev[-2],
             "minimum" if A > 0 else "maximum", phi[0] < phi[L // 2]))

print("\nPart 1b: two point masses in 3D, Phi solves stationarity of int [A (grad Phi)^2 + rho Phi]")
n = 64
kk = 2 * np.pi * np.fft.fftfreq(n)
KX, KY, KZ = np.meshgrid(kk, kk, kk, indexing='ij')
k2 = (2 - 2 * np.cos(KX)) + (2 - 2 * np.cos(KY)) + (2 - 2 * np.cos(KZ))
k2[0, 0, 0] = np.inf
for A in [+1.0, -1.0]:
    rho1 = np.zeros((n, n, n))
    rho1[0, 0, 0] = 1.0
    phik = -np.fft.fftn(rho1) / (2 * A * k2)  # stationarity: 2A k^2 Phi_k + rho_k = 0
    Phi1 = np.real(np.fft.ifftn(phik))
    row = []
    for r in [3, 5, 8, 12]:
        Eint = Phi1[r, 0, 0] - Phi1[n // 2, n // 2, n // 2]  # energy of unit mass 2 in field of mass 1
        row.append("r=%d E_int=%+.5f (-1/(8 pi A r)=%+.5f)" % (r, Eint, -1 / (8 * np.pi * A * r)))
    print("  A=%+.0f : " % A + " | ".join(row))

print("\nPart 2: full-zone kernel c(k) along x (infinite lattice, Nx=400, Nt=100)")
S, W = transverse_quarter_grid(100)
pxg = 2 * np.pi * (np.arange(400) + 0.5) / 400 - np.pi
for M in [0.1, 1.0]:
    for label, (ap, aq, sch) in {'(A) lapse': (1, 0, 'mean'), '(B) mean': (1, 1, 'mean'),
                                 '(B) avgf': (1, 1, 'avgf')}.items():
        vals = []
        for k in [0.1, 0.5, 1.0, 2.0, 2.8]:
            pert, sea, t = second_order_density(M, k, ap, aq, pxg, S, W, scheme=sch)
            vals.append(pert + sea)
        print("  M=%.1f %-10s c(k=0.1,0.5,1,2,2.8) = " % (M, label) + " ".join("%+.5f" % v for v in vals))

print("\nPart 3: lattice Dirac sea + smooth mass sheet (Gaussian, width 2.5 sites), exact diagonalisation, L=32, Lt=8, M=0.3")
L, Lt, M = 32, 8, 0.3
h = 1e-3


def Evac(phi, presc):
    psi = phi if presc == 'B' else 0 * phi
    return vacuum_energy_chain(phi, psi, M, Lt, scheme='mean')


for presc in ['A', 'B']:
    E0 = Evac(np.zeros(L), presc)
    Ei = np.array([Evac(h * np.eye(L)[i], presc) for i in range(L)])
    Emi = np.array([Evac(-h * np.eye(L)[i], presc) for i in range(L)])
    H = np.zeros((L, L))
    for i in range(L):
        H[i, i] = (Ei[i] + Emi[i] - 2 * E0) / h ** 2
        for j in range(i + 1, L):
            Eij = Evac(h * (np.eye(L)[i] + np.eye(L)[j]), presc)
            H[i, j] = H[j, i] = (Eij - Ei[i] - Ei[j] + E0) / h ** 2
    grad = (Ei - Emi) / (2 * h)  # tadpole (uniform)
    P = np.eye(L) - 1.0 / L
    HP = P @ H @ P
    ev = np.linalg.eigvalsh(HP)
    ev_nz = ev[np.abs(ev) > 1e-8 * np.abs(ev).max()]
    sigma = 1.0 * Lt * Lt  # unit areal mass per transverse site
    xs = np.minimum(np.arange(L), L - np.arange(L))
    prof = np.exp(-xs ** 2 / (2 * 2.5 ** 2))
    prof /= prof.sum()
    rho = sigma * (prof - 1.0 / L)
    phi = -np.linalg.pinv(HP, rcond=1e-10) @ (P @ (rho + grad))
    print("  (%s) tadpole per site dE/dphi_x / Lt^2 = %+.5f (uniform: spread %.1e)"
          % (presc, grad.mean() / Lt ** 2, grad.std() / Lt ** 2))
    print("      Hessian (zero-mean subspace) eigenvalues: min %+.4e  max %+.4e  -> %s"
          % (ev_nz.min(), ev_nz.max(),
             "negative definite (stationary point is a MAXIMUM)" if ev_nz.max() < 0 else
             ("positive definite (minimum)" if ev_nz.min() > 0 else "indefinite")))
    print("      stationary profile phi(x)-phi(L/2), x=0,2,..,16: " + " ".join("%+.4f" % (phi[x] - phi[L // 2]) for x in range(0, 17, 2)))
    print("      => phi at the sheet is %s than far away: %s"
          % ("lower" if phi[0] < phi[L // 2] else "higher",
             "attractive" if phi[0] < phi[L // 2] else "repulsive"))
