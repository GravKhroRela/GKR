"""Q4: cold contact pressure P = 2 pi G kappa lambda^3 rho^2 -> n = 1 polytrope.
Lane-Emden radius, with and without compact/Plummer baryons; pressure/gravity on the plateau."""
from core import *
from scipy.integrate import solve_ivp

# Lane-Emden n = 1: theta'' + 2 theta'/xi + theta = 0 ; theta = sin(xi)/xi, xi1 = pi
sol = solve_ivp(lambda x, y: [y[1], -y[0] - 2 * y[1] / x], [1e-6, 4], [1 - 1e-12 / 6, -1e-6 / 3],
                events=lambda x, y: y[0], rtol=1e-12, atol=1e-14)
print(f"Lane-Emden n=1 first zero xi1 = {sol.t_events[0][0]:.10f} (pi = {np.pi:.10f})")
# alpha^2 = (n+1) K / (4 pi G) = 2 * 2 pi G kappa / (4 pi G) = kappa  -> R = pi sqrt(kappa lambda^3)
for kap in [0.01, 0.1, 1.0]:
    print(f"  kappa = {kap} kpc^2, lambda = 1: R = pi sqrt(kappa) = {np.pi*np.sqrt(kap):.4f} kpc")

# with baryons (Plummer a, M_b = 6e10): hydrostatic rho = rho_c - (Phi - Phi_c)/(2K), Poisson for both
G_kpc = GMSUN / KPC / 1e6       # G in kpc (km/s)^2 / Msun
def radius_with_baryons(rho_c, kap, a, Mb=6e10):
    K2 = 4 * np.pi * G_kpc * kap          # 2K in kpc^3 (km/s)^2/Msun... rho in Msun/kpc^3
    def rhs(r, y):
        rho, Mc = y
        gb = G_kpc * Mb * r / (r * r + a * a)**1.5 if a > 0 else 0.0
        gc = G_kpc * Mc / r**2
        return [-(gb + gc) / K2, 4 * np.pi * r * r * max(rho, 0)]
    ev = lambda r, y: y[0]; ev.terminal = True
    s = solve_ivp(rhs, [1e-8, 50], [rho_c, 0], events=ev, rtol=1e-10, atol=1e-6, max_step=0.01)
    return s.t_events[0][0], s.y_events[0][0][1]
kap = 0.1
for a in [0.0, 3.0]:
    print(f"baryons Plummer a = {a} kpc (a=0: no baryons):")
    for rho_c in [1e6, 1e7, 1e8, 1e9]:
        R, M = radius_with_baryons(rho_c, kap, a, Mb=6e10 if a > 0 else 0.0)
        print(f"  rho_c = {rho_c:.0e} Msun/kpc^3: core radius = {R:.4f} kpc, charge mass = {M:.3e} Msun")

# contact pressure force vs gravity on the plateau (rho ~ R^-2)
print("pressure-gradient / gravity on the plateau: 2 kappa m' (V_f/V)^2 / R^2")
for R in [30, 100, 300, 500]:
    r = r_of_kpc(R); t = target(r, UNIF); mp = dm_dr(r, UNIF)
    print(f"  R={R} kpc: {2*kap*mp/(R*R)/t['u2']:.2e}")
