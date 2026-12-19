"""1232 Q3 - trapped spin-imbalanced unitary Fermi gas at T = 0 in the local density approximation (LDA):
what holds the superfluid/normal interface?

Model (units hbar = 1, 2m = 1, so eps_F = k_F^2):
  superfluid (unpolarised, Bertsch xi_B):  P_SF(mu) = (2/5) mu^{5/2} xi_B^{-3/2} / (3 pi^2)
  normal (majority ideal + minority polarons, energy A eps_F_up, mass m*):
        P_N(mu_up, mu_dn) = (2/5)/(6 pi^2) [ mu_up^{5/2} + (m*/m)^{3/2} (mu_dn - A mu_up)_+^{5/2} ]
  (thermodynamically consistent: n_s = dP/dmu_s).  Grand canonical: the phase with the larger pressure wins,
  so coexistence  <=>  P_SF = P_N  (mechanical equilibrium).  Trap: mu_s(r) = mu_s0 - r^2/2 (isotropic after rescaling).
Parameters: xi_B = 0.37 (Ku et al. 2012, from memory; 0.42 = 2006 QMC value, from memory), A = -0.615, m*/m = 1.20 (polaron values quoted by Schirotzek et al. 2009, verified).
Checks against Shin et al. 2008 (verified): h_c/mu ~ 0.95, normal-phase polarisation at the boundary ~ 0.36 (0.30-0.40).
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

XI, A, MS = 0.37, -0.615, 1.20
c = 1 / (6 * np.pi**2)

def P_SF(mu): return (2 / 5) * 2 * c * np.maximum(mu, 0)**2.5 * XI**-1.5
def n_SF(mu): return 2 * c * np.maximum(mu, 0)**1.5 * XI**-1.5           # total density (both spins)
def P_N(mu_u, mu_d):
    x = np.maximum(mu_d - A * mu_u, 0)
    return (2 / 5) * c * (np.maximum(mu_u, 0)**2.5 + MS**1.5 * x**2.5)
def n_N(mu_u, mu_d):
    x = np.maximum(mu_d - A * mu_u, 0)
    nd = c * MS**1.5 * x**1.5
    nu = c * np.maximum(mu_u, 0)**1.5 - A * nd        # dP/dmu_up
    return nu, nd

# --- homogeneous Clogston-Chandrasekhar point at unitarity
f = lambda hr: P_N(1 + hr, 1 - hr) - P_SF(1.0)
hc = brentq(f, 0.01, 3.0)
nu, nd = n_N(1 + hc, 1 - hc)
print("=== homogeneous first-order point (mu = 1) ===")
print(f"h_c/mu = {hc:.3f}  (Shin et al. 2008: ~0.95) ; normal-phase polarisation at coexistence (n_up-n_dn)/(n_up+n_dn) = {(nu-nd)/(nu+nd):.3f} (measured ~0.36)")
print(f"density jump: n_SF = {n_SF(1.0):.4f}, n_N = {nu+nd:.4f}  ratio {n_SF(1.0)/(nu+nd):.3f} ;  pressures equal: {P_SF(1.0):.5f} = {P_N(1+hc,1-hc):.5f}")
# fully polarised normal phase (no polarons): what the condition would give
hc_fp = brentq(lambda hr: (2/5)*c*(1+hr)**2.5 - P_SF(1.0), 0.01, 5.0)
print(f"(without minority polarons: h_c/mu = {hc_fp:.3f} - the normal phase pressure sets the interface)")
print("sensitivity to the superfluid equation of state (xi_B):")
for xi in [0.37, 0.40, 0.42, 0.44]:
    Psf = (2 / 5) * 2 * c * xi**-1.5
    hcx = brentq(lambda hr: P_N(1 + hr, 1 - hr) - Psf, 0.01, 3.0)
    a, b = n_N(1 + hcx, 1 - hcx)
    print(f"   xi_B = {xi:.2f}: h_c/mu = {hcx:.3f}, normal polarisation at the boundary = {(a-b)/(a+b):.3f}, x = n_dn/n_up = {b/a:.3f}")

# --- trap
print("\n=== trapped cloud (LDA): mu(r) = mu0 - r^2/2, h fixed ===")
mu0, h = 1.0, 0.40
Rc = np.sqrt(2 * (mu0 - h / hc))                     # interface where h/mu(r) = h_c
print(f"mu0 = {mu0}, h = {h}: interface at R_c = {Rc:.4f} (where h/mu = h_c)")
r = np.linspace(0, 3, 300001)
mu = mu0 - r**2 / 2
sf = (r < Rc)
P = np.where(sf, P_SF(mu), P_N(mu + h, mu - h))
nu_r, nd_r = n_N(mu + h, mu - h)
n = np.where(sf, n_SF(mu), nu_r + nd_r)
i = np.searchsorted(r, Rc)
print(f"P just inside = {P[i-1]:.6f}, just outside = {P[i+1]:.6f}  (continuous) ; n inside = {n[i-1]:.5f}, outside = {n[i+1]:.5f} (jump)")
dP = np.gradient(P, r)
res = np.max(np.abs((dP + n * r)[np.abs(r - Rc) > 1e-3][:-10]))
print(f"hydrostatic balance dP/dr = -n dV/dr in both phases: max residual {res:.2e} (pressure scale {P[0]:.3f})")
N_up = 4 * np.pi * np.trapezoid(np.where(sf, n_SF(mu) / 2, nu_r) * r**2, r)
N_dn = 4 * np.pi * np.trapezoid(np.where(sf, n_SF(mu) / 2, nd_r) * r**2, r)
print(f"N_up = {N_up:.4f}, N_dn = {N_dn:.4f}, global polarisation {(N_up-N_dn)/(N_up+N_dn):.3f}")
# force on the interface: jump of the stress = 0 (P continuous); what each phase's pressure carries at R_c
print(f"pressure carried across the interface: P(R_c) = {P[i]:.5f} = {P[i]/P[0]:.3f} P(0)")

print("\n=== the GKR-like limit: a normal phase WITHOUT pressure ===")
print("P_N = 0 (cold dust) -> coexistence would need P_SF(mu) = 0, i.e. mu = 0: the superfluid fills the trap, no interface")
print("inside the cloud. If in addition the superfluid had no pressure, any interface position is indifferent (no restoring force)")
print("and any extra inward stress (tension, a cost of the paired phase) makes it shrink: the GKR situation.")

print("\n=== interface tension (De Silva & Mueller 2006, verified): sigma = (hbar^2/2m) n_s^{4/3} eta, eta ~ 1e-3 ===")
eta = 1.0e-3
for kFR in [30, 100, 300, 1000]:
    # in trap units, R_c ~ few; choose k_F at the interface: k_F^3 = 3 pi^2 n_s
    ns = n_SF(mu0 - Rc**2 / 2)
    kF = (3 * np.pi**2 * ns)**(1 / 3)
    Rscale = kFR / kF
    sig = ns**(4 / 3) * eta
    lap = 2 * sig / Rscale
    print(f"   k_F R = {kFR:5d}: Laplace 2 sigma/R / P(R_c) = {lap/P[i]:.2e}")
print("GKR: wall width ~ ell = sqrt(K_u/PI0) ~ 350 kpc ~ domain radius; Laplace term B = 1.1-72 PI0 against a bulk pressure 0.")
