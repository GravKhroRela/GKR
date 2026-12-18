"""Q0 (instability without penalty) and Q3a (penalty / latent heat on the background).

u-equation from L_u = -(K_u/2) g^{mn} d_m u d_n u and selection energy E = A lam - B lam^2,
lam = sin^2(pi u/2) ~ (pi u/2)^2 near u = 0:
    u'' + 3H u' = -(pi^2 c^2 A / (2 K_u)) u + c^2 lap u
=> uniform-mode growth rate Gamma = pi c sqrt(|A| / (2 K_u)) when A < 0.
Near u = 1 (v = 1 - u): lam ~ 1 - (pi v/2)^2, E ~ E(1) - (A - 2B)(pi v/2)^2
=> polarised state unstable if A > 2B, rate pi c sqrt((A - 2B)/(2 K_u)).
"""
import numpy as np
from scipy.optimize import minimize_scalar
from vcommon import *

print("=== constants ===")
print(f"H0 = {H0:.4e} 1/s, rho_crit0 = {RHO_CRIT0:.4e} kg/m^3, rho_c_bar0 = {rho_c_bar(0):.4e}")
print(f"Omega_r = {OM_R:.3e}, Omega_L = {OM_L:.4f}, P = {P:.4e} J/m, (sigma*/c)^2 = {(SIG/c)**2:.4e}")
print(f"gamma c^2 = ({np.sqrt(GAMMA)*c/1e3:.1f} km/s)^2 vs sigma*^2 = ({SIG/1e3:.0f} km/s)^2")

print("\n=== Q0(a): background, Pi = 0, q = 0 => A = -rho_c sigma*^2 ===")
zs = [0, 0.5, 1, 3, 10, 30, 100, 1100, 3400, 1e4, 1e6, 1e9, 1e11, 1e12]
for z in zs:
    A = rho_c_bar(z) * SIG**2
    Gam = np.pi * c * np.sqrt(A / (2 * KU))
    kmax = np.pi * np.sqrt(A / (2 * KU))
    Lmin = 2 * np.pi / kmax
    print(f"z={z:9.3g}: Gamma/H = {Gam/H(z):9.3g}  Gamma = {Gam:.3e} 1/s  "
          f"unstable for physical wavelength > {Lmin/Mpc:.3g} Mpc  (Hubble length {c/H(z)/Mpc:.3g} Mpc)")
# matter-era analytic value
val = np.pi * c * SIG * np.sqrt(3 * OM_C / (16 * np.pi * G * OM_M * KU))
print(f"matter era plateau: Gamma/H -> pi c sigma* sqrt(3 Om_c/(16 pi G Om_m K_u)) = {val:.4g}")
# quantum seed estimate: canonical chi = sqrt(K_u) u ; <chi^2> ~ hbar c / L^2  per mode of size L
for L in [1 * kpc, 1 * Mpc]:
    du = np.sqrt(hbar * c / (KU * L**2))
    print(f"quantum seed on L = {L/kpc:.0f} kpc: delta u ~ {du:.2e}, e-folds to u ~ 1: {np.log(1/du):.0f}")

print("\n=== Q0(b): polarised galaxy with sigma* = 0 (Pi >= 0 only worsens) ===")
print("A - 2B_q = (U1(q) - q^2/2)/(4 pi G) + Pi  > 0 for every q > 0  => polarised state unstable")
for x in [0.01, 0.05, 0.1, 0.3, 0.6, 0.9]:
    q = x * A0
    d = (U1(q) - q**2 / 2) / (4 * np.pi * G)
    Gam = np.pi * c * np.sqrt(d / (2 * KU))
    # domain-size scale below which the K_u gradient (Dirichlet) would stabilise: Gamma = c pi / R
    Rmin = np.pi * c / Gam
    print(f"q = {x:4.2f} a0: (U1 - q^2/2)/(4piG) = {d:.3e} J/m^3, Gamma = {Gam:.3e} 1/s "
          f"(e-fold time {1/Gam/yr/1e6:.3g} Myr), stabilised only if domain R < {Rmin/kpc:.3g} kpc")
print("Energy check: E(1) - E(0) = A - B_q = U1(q)/4piG + Pi > 0: polarised state is also not the minimum.")

print("\n=== Q3(a): R(z) = Pi/(rho_c sigma*^2), Pi = dlam (P/2) Kbar^2, Kbar = 3H/c (comoving clock) ===")
def ratio(z, dlam):
    Pi = dlam * P / 2 * (3 * H(z) / c)**2
    return Pi / (rho_c_bar(z) * SIG**2)
def ratio_formula(z, dlam):
    return 1.5 * dlam / OM_C * (c / SIG)**2 * E2(z) / (1 + z)**3
for z in [0, 1, 1100]:
    print(f"check z={z}: direct {ratio(z,1e-6):.6g}  formula (H^2_mat = H0^2(1+z)^3) {ratio_formula(z,1e-6):.6g}")
f = lambda lz: E2(10**lz - 1) / (10**lz)**3
res = minimize_scalar(f, bounds=(0, 6), method='bounded')
zmin = 10**res.x - 1; fmin = res.fun
print(f"min over z of E^2/(1+z)^3 = {fmin:.5f} at z = {zmin:.2f} (Omega_m = {OM_M})")
dl_min = (2 / 3) * OM_C * (SIG / c)**2 / fmin
print(f"uniform-mode stability (R > 1 at all z): dlam > {dl_min:.4e}")
for marg, lab in [(2, 'x2 margin (= v26 relaxed half-cost criterion)'),
                  (4.5, 'linear region delta=1, theta = 3H(1-delta/3): (1+delta)/(1-delta/3)^2 = 4.5'),
                  (10, 'x10')]:
    print(f"   {lab}: dlam > {marg*dl_min:.3e}")
print("R(z) for dlam = 1e-6:")
for z in [0, 0.5, 1, 2, 5, 12, 100, 1100, 3400, 1e5, 1e8, 1e10]:
    print(f"   z = {z:8.3g}: R = {ratio(z, 1e-6):.4g}")
print("If 'H^2_matiere' is read as Om_m H0^2 (1+z)^3, the protocol formula is too large by 1/Om_m =", f"{1/OM_M:.3f}")
