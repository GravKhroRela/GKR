"""Integrator validation: with Theta forced to V_f^2/2 (constant) and the
point mass, the exact solution M_tot = V_f^2 r / G (rho_c = V_f^2/(4 pi G r^2),
M_c = (V_f^2 r - G M_b)/G) must be preserved.  Also: linear mode of the
isothermal about the SIS, u ~ r^{-1/2} cos(sqrt7/2 ln r)."""
import numpy as np
from core import G, A0, Baryons, solve_hydro
bar = Baryons("point", 6e10)
bar.tabulate()
Vf2 = bar.Vf**2
bar._it[:] = 2.0 / Vf2                      # Theta := Vf^2/2 everywhere
r0 = 2 * bar.rb
mu0 = Vf2 * r0 - bar.GM
Pt0 = (Vf2 / r0**2) * (Vf2 / 2)               # 4piG rho Theta
from scipy.integrate import solve_ivp
def rhs(x, y):
    r = np.exp(x); it = 2.0 / Vf2
    g = bar.gb(r) + y[1] / r**2
    return [-g * it * r, r**3 * np.exp(y[0]) * it]
s = solve_ivp(rhs, (np.log(r0), np.log(5000.0)), [np.log(Pt0), mu0],
              method="DOP853", rtol=1e-11, atol=1e-12, dense_output=True)
for r in [20, 50, 100, 500, 5000]:
    y = s.sol(np.log(r))
    Vc = np.sqrt(bar.gb(r) * r + y[1] / r)
    print(f"exact test r={r:6}: Vc/Vf - 1 = {Vc/bar.Vf-1:+.2e}")
# perturbed: +1% in mu0 -> deviation should decay ~ r^-1/2 with period
# in ln r of 2 pi / (sqrt7/2) = 4.75
s2 = solve_ivp(rhs, (np.log(r0), np.log(1e7)), [np.log(Pt0), 1.01 * mu0],
               method="DOP853", rtol=1e-11, atol=1e-12, dense_output=True)
xs = np.linspace(np.log(r0), np.log(1e7), 20000)
u = np.array([np.sqrt(bar.gb(np.exp(x)) * np.exp(x) + s2.sol(x)[1] / np.exp(x)) / bar.Vf - 1 for x in xs])
# zero crossings
zc = xs[1:][np.sign(u[1:]) != np.sign(u[:-1])]
print("zero crossings ln r:", np.round(zc, 3), " spacing:", np.round(np.diff(zc), 3),
      " expected half-period", round(np.pi / (np.sqrt(7) / 2), 3))
env = [np.max(np.abs(u[(xs > a) & (xs < a + 2.4)])) * np.exp(0.5 * (a + 1.2)) for a in [4, 8, 12]]
print("envelope * r^1/2 (should be ~ const):", np.round(env, 4))
