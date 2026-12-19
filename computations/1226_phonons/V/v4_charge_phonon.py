"""1226 V - static exchange of the existing charge phonon (Ph1) with the state field.
Quadratic energy per Fourier mode (planar, modulation along mu, as in 1223/v27 (v)):
  E2 = 1/2 rho (omega0^2 + c_s^2 k^2) |xi|^2 - sig*^2 rho (i k xi) dlam* + c.c./2 + 1/2 [K_u k^2/(pi^2 lam0(1-lam0)) + E''] |dlam|^2
Integrating xi: E2_eff = 1/2 [K_u k^2/(pi^2 lam0(1-lam0)) - sig*^4 k^2/(4piG V''(1 + l_c^2 k^2)) + E''] |dlam|^2,
l_c = c_s/omega0 = sqrt(kappa/V''). Criterion: lam_ph = lam0(1-lam0) sig*^2/(2 V_inf^2 V'') > 1. Period 2 pi/k*.
Approximation as in 1223: the coupling through d(support)/dlam and the (1-lam)^2 self-gravity are dropped."""
import numpy as np
from scipy.optimize import minimize_scalar
import lib1226 as L

lam0 = 0.5
for r in [30, 60, 100, 140, 170]:
    q = L.q_mw(r)[0]; Vpp = L.d2V(q); lc = np.sqrt(L.KAPPA / Vpp)
    a = L.KU / (np.pi**2 * lam0 * (1 - lam0))
    b = L.SIGS**4 / (L.FOURPIG * Vpp)
    lam_ph = lam0 * (1 - lam0) * L.SIGS**2 / (2 * L.VINF**2 * Vpp)
    Ek = lambda lk: (a - b / (1 + (lc * np.exp(lk))**2)) * np.exp(lk)**2
    res = minimize_scalar(Ek, bounds=(np.log(1e-3 / lc), np.log(1e3 / lc)), method='bounded')
    kstar = np.exp(res.x)
    kan = np.sqrt(np.sqrt(b / a) - 1) / lc if b > a else 0.0
    print(f"r={r:4d}: b/a = {b/a:7.1f} (lam_ph = {lam_ph:7.1f}), l_c = {lc:.3f} kpc, k* = {kstar:.3f} (analytic {kan:.3f}) /kpc,"
          f" period 2pi/k* = {2*np.pi/kstar:.2f} kpc, gradient gain at k* = {res.fun/(L.PI0):.3e} Pi0 per unit dlam^2")
print("1223 found periods of 1.6-4.6 kpc under thick walls (with E'' and the full wall); same order.")
