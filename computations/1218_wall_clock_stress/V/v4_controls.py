"""1218 / V - Q4. Controls: selection thresholds, background stability, clock-mode speed, velocity bump.
The resolved clock adds nothing to Pi(lam) except the global factor (1+a)^2 (a = A/K0 ~ f/(2-f)) and the
outward a.C.a term (<= 6e-6 Pi0). Thresholds scale with Pi0 -> Pi0 (1+a)^2.
"""
import numpy as np
from lib1218 import *

print("(1) selection thresholds (birth : coexistence : return = 1 : 1/2 : 1/4), units of mean charge density")
base = np.array([25.1, 12.6, 6.3])
for f in [0.0, 0.003, 0.01, 0.02]:
    a = f / (2 - f)
    print(f"   f = {f:5.3f}  a = {a:.4f}:  " + " / ".join(f"{x:.2f}" for x in base * (1 + a)**2)
          + f"   (shift {((1+a)**2-1)*100:.1f} %, ratios unchanged)")
print("   own computation of birth threshold: Pi0/(sig*^2 rho_bar_c) = %.1f (article 25.1; Omega_c convention)" % (PI0_gal / 248**2 / RHOBAR_C))

print("\n(2) background stability ratio (net cost / latent heat) >= 7.9 -> x (1+a)^2 : %.2f - %.2f  (more stable; f(z~1) < f(0))"
      % (7.9 * (1 + 0.003 / 1.997)**2, 7.9 * (1 + 0.02 / 1.98)**2))

print("\n(3) clock tilt = aether peculiar flow relative to the static galaxy, |v_ae| ~ (H/2) r (relaxed interior):")
for r in [8.0, 50.0, 180.0, 500.0]:
    v = 0.5 * H0 * r * kpc / 1e3
    print(f"   r = {r:5.0f} kpc: v_ae ~ {v:6.2f} km/s ; (v/c)^2 = {(v*1e3/c)**2:.1e} ; alpha1-type correction |alpha1| (v/c)^2 = {4*ALPHA*(v*1e3/c)**2:.1e}")
print("   clock-mode speed: the static solution is a zero-energy tilt + local dK; the perturbation operator (quadratic action)"
      "\n   is unchanged at linear order; corrections O(n^2) <= %.0e. Speed = c as in the article (no new term added)." % ((0.5*H0*600*kpc/c)**2))

print("\n(4) velocity bump: new radial force on baryons from the clock sector")
for r in [10.0, 30.0, 100.0]:
    print(f"   r = {r:5.0f} kpc: G_N jump alpha/2 = {ALPHA/2:.1e} -> dV/V = {ALPHA/4:.1e} (only at the wall); tilt-induced dV/V ~ (v_ae/c)^2 ~ {(0.5*H0*r*kpc/c)**2:.0e}")
print("   -> no bump: the clock adds no force inside the domain; a 0.01-dex SPARC-level bump would need dV/V ~ 1e-2.")
