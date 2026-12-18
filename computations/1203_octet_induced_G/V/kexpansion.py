"""Check 2: small-k expansion of the static vacuum response on the infinite lattice
(Brillouin-zone integrals, no finite L), for phi only (A), psi only, and phi = psi (B).

c(k) = Delta E / (V eps^2) = a0 + a2 k^2 + a4 k^4 + ...   ;   K = 2 a2  (E = int K (grad f)^2)
Decomposition: K_tot = K_pp + 2 K_pq + K_qq.
Covariant (Einstein-Hilbert) expectation for the static energy (1/8piG)[-(grad psi)^2 + 2 grad phi.grad psi]:
  K_pp = 0, K_pq = +1/(8 pi G), K_qq = -1/(8 pi G), K_tot = +1/(8 pi G).
"""
import sys
import numpy as np
from common import second_order_density, transverse_quarter_grid, vacuum_energy_per_site


def coeffs(M, scheme, Nx, Nt, ks, chunk=64):
    S, W = transverse_quarter_grid(Nt)
    px_all = 2 * np.pi * (np.arange(Nx) + 0.5) / Nx - np.pi
    out = {}
    for name, (ap, aq) in {'pp': (1, 0), 'qq': (0, 1), 'tot': (1, 1)}.items():
        vals = []
        for k in ks:
            acc = 0.0
            for i0 in range(0, Nx, chunk):
                px = px_all[i0:i0 + chunk]
                pert, sea, t = second_order_density(M, k, ap, aq, px, S, W, scheme=scheme)
                acc += (pert + sea) * len(px) / Nx
            vals.append(acc)
        vals = np.array(vals)
        # fit c(k) = a0 + a2 k^2 + a4 k^4 + a6 k^6
        Amat = np.vstack([np.ones_like(ks), ks ** 2, ks ** 4, ks ** 6]).T
        sol = np.linalg.solve(Amat, vals) if len(ks) == 4 else np.linalg.lstsq(Amat, vals, rcond=None)[0]
        out[name] = (sol[0], sol[1], vals)
    return out


def run(M, scheme, Nx, Nt, delta):
    ks = delta * np.array([1.0, 2.0, 3.0, 4.0])
    o = coeffs(M, scheme, Nx, Nt, ks)
    a0 = {n: o[n][0] for n in o}
    K = {n: 2 * o[n][1] for n in o}
    K['pq'] = 0.5 * (K['tot'] - K['pp'] - K['qq'])
    return a0, K


if __name__ == '__main__':
    print("Convergence / stability tests (scheme 'mean'):")
    for M in [1.0, 0.1]:
        for (Nx, Nt, delta) in [(200, 50, 0.02 * M), (400, 100, 0.02 * M), (400, 100, 0.05 * M), (800, 200, 0.02 * M)]:
            a0, K = run(M, 'mean', Nx, Nt, delta)
            print("  M=%.2f Nx=%d Nt=%d delta=%.4f : K_pp=%.7f K_qq=%.7f K_tot=%.7f K_pq=%.7f | a0_tot=%.7f"
                  % (M, Nx, Nt, delta, K['pp'], K['qq'], K['tot'], K['pq'], a0['tot']))
    sys.stdout.flush()
    print("\nMain table (Nx=800, Nt=200 ; M=0.01 uses finite k fit with delta=0.02, see note):")
    print("%-6s %-5s %12s %12s %12s %12s %12s %12s %12s" % ("M", "schm", "a0_pp", "K_pp", "a0_tot", "K_tot", "K_qq", "K_pq", "e0/site"))
    S, W = transverse_quarter_grid(200)
    for M in [0.01, 0.1, 1.0]:
        for scheme in ['mean', 'avgf']:
            delta = 0.02 if M < 0.05 else 0.02 * M
            a0, K = run(M, scheme, 800, 200, delta)
            pxg = 2 * np.pi * (np.arange(800) + 0.5) / 800 - np.pi
            e0 = vacuum_energy_per_site(M, pxg, S, W)
            print("%-6.2f %-5s %12.7f %12.7f %12.7f %12.7f %12.7f %12.7f %12.6f"
                  % (M, scheme, a0['pp'], K['pp'], a0['tot'], K['tot'], K['qq'], K['pq'], e0))
            sys.stdout.flush()
