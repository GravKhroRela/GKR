"""Check 5: kappa, d/l_P and vacuum-energy ratio (Q2, Q3), from the k^2 coefficients K = 2 a2.
G_ind = 1/(8 pi K) (units d = hbar c = 1) = kappa/pi  =>  kappa = 1/(8 K) ;  d = sqrt(pi/kappa) l_P.
"""
import numpy as np
from kexpansion import run
from common import transverse_quarter_grid, vacuum_energy_per_site

hbar_c = 3.16152677e-26   # J m
lP = 1.616255e-35         # m
eps_L = 6e-10             # J/m^3 (protocol value)

Nx, Nt = 800, 200
S, W = transverse_quarter_grid(Nt)
pxg = 2 * np.pi * (np.arange(Nx) + 0.5) / Nx - np.pi

# small-M asymptotics for 'avgf' (M = 0.01 is below the reach of the small-k Taylor fit):
Ms = np.array([0.05, 0.075, 0.1, 0.15, 0.2, 0.25, 0.3])
Ks = np.array([run(M, 'avgf', Nx, Nt, 0.02 * M)[1]['tot'] for M in Ms])
X = np.vstack([Ms ** 2, Ms ** 2 * np.log(Ms), Ms ** 4, Ms ** 4 * np.log(Ms)]).T
c1, cL, c2, c3 = np.linalg.lstsq(X, Ks, rcond=None)[0]
print("avgf K_tot(M) ~ c1 M^2 + cL M^2 lnM + ... : c1=%.5f cL=%.5f (1/3pi^2=%.5f); zero crossing M*=%.3f"
      % (c1, cL, 1 / (3 * np.pi ** 2), np.exp(-c1 / cL)))

print("\n%-6s %-12s %12s %12s %12s %14s %14s" % ("M", "coupling", "K", "kappa", "d/l_P", "e0 [hbar c/d^4]", "|e0|/eps_L"))
for M in [0.01, 0.1, 1.0]:
    e0 = vacuum_energy_per_site(M, pxg, S, W)
    for label, scheme in [('(B) mean', 'mean'), ('(B) avgf', 'avgf')]:
        if scheme == 'avgf' and M < 0.05:
            K = c1 * M ** 2 + cL * M ** 2 * np.log(M)
        else:
            K = run(M, scheme, Nx, Nt, 0.02 * M if M >= 0.05 else 0.02)[1]['tot']
        kappa = 1 / (8 * K)
        if kappa > 0:
            d = np.sqrt(np.pi / kappa) * lP
            rho = abs(e0) * hbar_c / d ** 4
            print("%-6.2f %-12s %12.6f %12.4f %12.4f %14.5f %14.3e" % (M, label, K, kappa, d / lP, e0, rho / eps_L))
        else:
            print("%-6.2f %-12s %12.6f %12.4f %12s %14.5f %14s" % (M, label, K, kappa, "none (G<0)", e0, "-"))
    print("%-6.2f %-12s %12s %12s %12s %14.5f %14s" % (M, '(A) lapse', "0 (exact)", "infinite", "none", e0, "-"))
