"""Test of the vectorised RK4 Poisson-Boltzmann integrator on the pure isothermal sphere."""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1118/V')
import numpy as np
from scipy.integrate import solve_ivp
import v1118_core as c

sig = 100.0; rho0 = 1e8            # km/s, Msun/kpc^3
rs = sig / np.sqrt(4 * np.pi * c.G * rho0)   # Lane-Emden scale
xi = np.array([1, 2, 3, 6.451, 10, 30, 100, 300, 1000, 3000])
r = xi * rs
g = dict(r=r, Vg=0 * r, Vd=0 * r, Vb=0 * r)
for h in (0.05, 0.02, 0.01):
    S = c.IsoSolver(g, hmax=h)
    M = S.Mc(np.array([rho0]), np.array([sig ** 2]), 0.0, 0.0)[:, 0]
    V2s = c.G * M / r / sig ** 2
    print('hmax=%.2f  Vc^2/sigma^2 at xi=' % h, ' '.join('%g:%.5f' % (a, b) for a, b in zip(xi, V2s)))
# reference: Lane-Emden isothermal psi'' + 2psi'/xi = exp(-psi)
def fle(x, y): return [y[1], np.exp(-y[0]) - 2 * y[1] / x]
x0 = 1e-6
sol = solve_ivp(fle, [x0, 3000], [x0 ** 2 / 6, x0 / 3], rtol=1e-11, atol=1e-13, dense_output=True)
ps = sol.sol(xi)
print('reference xi*psi\'          :', ' '.join('%g:%.5f' % (a, b) for a, b in zip(xi, xi * ps[1])))
print('Bonnor-Ebert check rho0/rho(6.451) = %.3f (expected 14.04)' % np.exp(sol.sol(6.451)[0]))
print('rho xi^2/rho0 at large xi (->2):', ' '.join('%g:%.4f' % (a, xx ** 2 * np.exp(-p)) for a, xx, p in zip(xi[-4:], xi[-4:], ps[0][-4:])))
