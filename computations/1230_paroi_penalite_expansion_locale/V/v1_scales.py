"""1230 / V - Q1: definition and cost of the A1 penalty  Pi_A = lam (P/2) lam_kh theta^2  (theta = div of charge flow).
Non-relativistic: theta_c c = 3H + div v_pec  ->  in a bound region at rest theta_c = 0.
Cost per unit volume of a flow divergence theta [km/s/kpc]:  Pi_A / PI0 = (theta / 3H0)^2  (lam = 1).
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1230/V')
import numpy as np
from lib1230 import *

print(f"PI0 = {PI0_SI:.4e} J/m^3 = {PI0:.4e} Msun (km/s)^2/kpc^3 ; 3H0 = {3*H0_KPC:.4f} km/s/kpc ; alpha = {ALPHA:g}")
print(f"rho_bar(charge) from birth threshold = {RHOBAR_C:.2f} Msun/kpc^3 = {RHOBAR_C/RHOCRIT0:.3f} rho_crit")

# --- 1. generic ratios for the law (deep, isothermal) charge rho = V^2/(4 pi G r^2) ---
print("\n1. Ratios for a law charge (rho = V^2/4piG r^2), flow divergence theta = v/L:")
print("   Pi_A/(sig*^2 rho) = (alpha/4)(c/sig*)^2 (theta r/V)^2 ; Pi_A/(rho v^2/2) = (alpha/2)(c/V)^2 (r/L)^2")
k1 = ALPHA / 4 * (C_KMS / SIGS)**2
print(f"   (alpha/4)(c/sig*)^2 = {k1:.3f}")
for Vc in [50, 100, 173, 250]:
    k2 = ALPHA / 2 * (C_KMS / Vc)**2
    Lc = np.sqrt(ALPHA / 2) * C_KMS / Vc
    print(f"   V = {Vc:3d} km/s : (alpha/2)(c/V)^2 = {k2:6.2f} -> penalty > kinetic energy for L < {np.sqrt(k2):.2f} r ;"
          f"  1/k_c = r (c/V) sqrt(alpha/2) = {Lc:.2f} r")

# --- 2. concrete flows ---
def row(name, theta, rho_loc, v):
    x2 = (theta / (3 * H0_KPC))**2
    S = SIGS**2 * rho_loc / PI0
    KE = 0.5 * rho_loc * v**2 / PI0
    print(f"   {name:58s} theta={theta:9.3g} km/s/kpc  (theta/3H)^2={x2:9.3g}  Pi_A={x2:9.3g} PI0 | sig*^2 rho={S:9.3g} PI0 | rho v^2/2={KE:9.3g} PI0")
print("\n2. Concrete flows inside a polarised domain (lam = 1), smoothing scale ell_Psi = 0.5 pc unless stated:")
rho_sun = 0.01e9            # Msun/kpc^3 (0.01 Msun/pc^3, local charge order)
row("charge perturbation 1 km/s over 1 pc (solar circle)", 1.0 / 1e-3, rho_sun, 1.0)
row("bar-driven charge flow 10 km/s over 2 kpc (r ~ 6 kpc)", 10 / 2.0, 173**2 / (FOURPIG * 6**2), 10)
row("accreted charge settling, 350 km/s over 50 kpc at r ~ 150 kpc", 350 / 50, 173**2 / (FOURPIG * 150**2), 350)
row("same, smoothed over the whole domain (300 kpc)", 350 / 300, 173**2 / (FOURPIG * 150**2), 350)
f_s = 0.9
row("dSph dust charge (total current) 200 km/s, R=1 kpc, weight 0.9", f_s * 200 / 1.0, 1e8, 200)
row("Hubble-flow charge in the background (reference)", 3 * H0_KPC, RHOBAR_C, 0)
print("   infall zone outside splashback: see v2 (LCDM spherical infall): (theta/3H)^2 <= 0.3 for r > 0.5 R_ta, 3-10 at 0.27-0.34 R_ta (inside R_sp)")

# --- 3. compression stiffening of the supported charge ---
print("\n3. Linear modes of a static polarised charge with A1 (phase-space form, H gains +beta lam (div v)^2/2 >= 0):")
print("   mass flux j = (rho + beta lam k^2) v_S ;  omega^2 = omega0^2 (1 + beta lam k^2/rho) ;  beta = c^2 alpha/(8 pi G)")
for Vc, r in [(173, 8.0), (173, 50.0), (173, 180.0), (50, 5.0)]:
    rho = Vc**2 / (FOURPIG * r**2)
    beta_over_rho = C_KMS**2 * ALPHA / (8 * np.pi * G * rho)          # kpc^2
    for kr in [1.0, 3.0, 10.0]:
        k = kr / r
        print(f"   V={Vc:3d} r={r:5.0f} kpc  k r={kr:4.0f}:  beta k^2/rho = {beta_over_rho*k**2:9.3g}  omega/omega0 = {np.sqrt(1+beta_over_rho*k**2):7.2f}")
vgmax = C_KMS * np.sqrt(ALPHA / 2)
print(f"   max group velocity <= Omega r (c/V) sqrt(alpha/2) = c sqrt(alpha/2) = {vgmax:.0f} km/s  (independent of rho; < c)")
print("   v27 states any term null at equilibrium changes the charge stiffness by <= 1+nu_r <= 1.4: A1 is velocity-dependent")
print("   (changes inertia of compressive motions), hence outside that theorem's hypotheses.")

# --- 4. quantum scales vs smoothing ---
print("\n4. de Broglie length hbar/(m sigma) vs ell_Psi = 0.5 pc:")
hbarc_eVm = 1.97327e-7
for mc2 in [6e-3, 1.2e-2]:
    for sig in [30, 200]:
        lam_dB = hbarc_eVm / mc2 * (C_KMS / sig)
        print(f"   m c^2 = {mc2:.1e} eV, sigma = {sig:3d} km/s : hbar/(m sigma) = {lam_dB:.3e} m = {lam_dB/KPC_M*1e3:.2e} pc")

# --- 5. smoothing scale needed so that internal flows pay < 1 % of the latent heat ---
print("\n5. Condition Pi_A < 0.01 sig*^2 rho for a law charge: theta_bar r / V < %.3f" % np.sqrt(0.01 / k1))
print("   i.e. the smoothed divergence must be ~10x below the dynamical rate V/r: flows must be averaged over the whole domain.")
