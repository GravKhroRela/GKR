"""Check 1: exact diagonalisation (x-chain at fixed py,pz) against the second-order
(Lindhard + seagull) formula, on the same finite lattice. Also checks concavity in (A)
at finite amplitude and for random lapse fields."""
import numpy as np
from common import (check_clifford, vacuum_energy_chain, second_order_density,
                    transverse_full_grid)

print("Clifford check (max error):", check_clifford())

L, Lt = 12, 12
V = L * Lt * Lt
eps = 1e-3
xs = np.arange(L)
S, W = transverse_full_grid(Lt)
px = 2 * np.pi * np.arange(L) / L

print("\nL = %d, Lt = %d ; coefficient c = Delta E / (V eps^2) for field = eps cos(k x)" % (L, Lt))
print("%-5s %-5s %-6s %-8s %14s %14s %10s" % ("M", "n", "scheme", "config", "exact", "lindhard", "diff"))
for M in [0.1, 1.0]:
    E0 = vacuum_energy_chain(np.zeros(L), np.zeros(L), M, Lt)
    for n in [1, 2, 3]:
        k = 2 * np.pi * n / L
        c = np.cos(k * xs)
        for scheme in ['mean', 'avgf']:
            for name, (a_phi, a_psi) in {'phi': (1, 0), 'psi': (0, 1), 'phi=psi': (1, 1)}.items():
                if scheme == 'avgf' and name == 'phi':
                    continue  # identical to 'mean' (linear link weight)
                Ep = vacuum_energy_chain(eps * a_phi * c, eps * a_psi * c, M, Lt, scheme=scheme)
                Em = vacuum_energy_chain(-eps * a_phi * c, -eps * a_psi * c, M, Lt, scheme=scheme)
                exact = (Ep + Em - 2 * E0) / 2 / (V * eps ** 2)
                pert, sea, t = second_order_density(M, k, a_phi, a_psi, px, S, W, scheme=scheme)
                lin = pert + sea
                print("%-5.2f %-5d %-6s %-8s %14.8f %14.8f %10.2e" % (M, n, scheme, name, exact, lin, exact - lin))

print("\nConcavity in (A) at finite amplitude (psi = 0):")
rng = np.random.default_rng(1)
for M in [0.1, 1.0]:
    E0 = vacuum_energy_chain(np.zeros(L), np.zeros(L), M, Lt)
    for amp in [0.1, 0.3, 0.6]:
        phi = amp * np.cos(2 * np.pi * xs / L)
        d2 = vacuum_energy_chain(phi, 0 * phi, M, Lt) + vacuum_energy_chain(-phi, 0 * phi, M, Lt) - 2 * E0
        print("  M=%.2f amp=%.1f  E(+)+E(-)-2E(0) = %.6e  (per site %.3e)" % (M, amp, d2, d2 / V))
    worst = -np.inf
    for trial in range(20):
        f1 = 0.4 * rng.standard_normal(L)
        f2 = 0.4 * rng.standard_normal(L)
        e1 = vacuum_energy_chain(f1, 0 * f1, M, 6)
        e2 = vacuum_energy_chain(f2, 0 * f2, M, 6)
        em = vacuum_energy_chain(0.5 * (f1 + f2), 0 * f1, M, 6)
        worst = max(worst, 0.5 * (e1 + e2) - em)  # concave <=> this <= 0
    print("  M=%.2f random fields: max of [ (E1+E2)/2 - E(mid) ] over 20 trials = %.3e (<= 0 means concave)" % (M, worst))
