"""Dossier 1253 - verifier V - Q1: splashback radius values from the published LCDM calibration.

R_sp/R200m = 0.54 [1 + 0.53 Om(z)] (1 + 1.36 exp(-Gamma/3.04))     More, Diemer & Kravtsov 2015 (arXiv:1504.05591, eq. 5)
Gamma = dln M / dln a measured from a/1.5 to a (z = 0.5 -> 0 at z = 0, as in that paper).
Accretion histories: Fakhouri, Ma & Boylan-Kolchin 2010 (mean, median), via lib1220.mah (re-used, not copied).
Masses quoted as M200c are converted to M200m with NFW + Dutton & Maccio 2014 c200c(M, z).
Run: python3 -I -B v1_splashback_values.py > v1_splashback_values_out.txt
"""
import sys
sys.path.append('/home/claude/gkr/dossier_1220/V')
import numpy as np
from scipy.optimize import brentq
from lib1220 import G, NFW, c_DM14, rhocrit, Ez, OM, mah, RHOCRIT0, PI0, SIGS

RHO_NAIS0 = PI0 / SIGS**2            # birth density today (= 6.6 rho_crit)


def Om_z(z): return OM * (1 + z)**3 / Ez(z)**2


def rsp_over_r200m(Gam, z=0.0):
    return 0.54 * (1 + 0.53 * Om_z(z)) * (1 + 1.36 * np.exp(-Gam / 3.04))


def m200m_from_m200c(M200c, z=0.0):
    h = NFW(M200c, z)
    rhom = OM * (1 + z)**3 * RHOCRIT0
    f = lambda R: h.M(R) - 4 * np.pi / 3 * 200 * rhom * R**3
    R = brentq(f, 0.5 * h.R200, 5 * h.R200)
    return h.M(R), R, h.R200, h.c


def gamma_F10(M0, z=0.0, kind="median"):
    """Gamma over [a/1.5, a] for a halo of mass M0 at redshift z (Fakhouri 2010 history re-integrated)."""
    a = 1 / (1 + z); a1 = a / 1.5; z1 = 1 / a1 - 1
    # integrate history from z to z1 starting at M0: shift by solving at z=0 with mah then rescale is not exact,
    # so integrate directly
    from scipy.integrate import solve_ivp
    from lib1220 import Mdot_F10, H0_GYR
    f = lambda zz, M: [-Mdot_F10(M[0], zz, kind) / ((1 + zz) * Ez(zz) * H0_GYR)]
    sol = solve_ivp(f, [z, z1], [M0], rtol=1e-9)
    M1 = sol.y[0][-1]
    return np.log(M0 / M1) / np.log(1.5)


print("=== A. Calibration R_sp/R200m (More, Diemer & Kravtsov 2015, eq. 5) ===")
print(" Gamma :   z=0     z=0.5    z=1     z=2     z=3")
for Gm in [0.3, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]:
    print(f" {Gm:4.1f}  : " + "  ".join(f"{rsp_over_r200m(Gm, z):6.3f}" for z in [0, 0.5, 1, 2, 3]))

print("\n=== B. Objects at z = 0 (Gamma from Fakhouri 2010 median / mean; M200c -> M200m with NFW-DM14) ===")
objs = [("MW 1.0e12", 1.0e12), ("MW 1.2e12", 1.2e12), ("MW 1.5e12", 1.5e12),
        ("LMC infall 1.4e11", 1.4e11), ("LMC infall 2.5e11", 2.5e11),
        ("M33 2.5e11", 2.5e11), ("M33 4.3e11", 4.3e11),
        ("Aquarius 6.8e8", 6.8e8), ("CVnIdwA 1.7e9", 1.7e9), ("WLM 8.3e9", 8.3e9), ("DDO154 1.26e10", 1.26e10),
        ("NGC2366 2.4e10", 2.4e10), ("halo 1e10", 1e10),
        ("group 1.2e13", 1.2e13), ("cluster 1e14", 1e14), ("cluster 1e15", 1e15)]
print(f"{'object':22s} {'c200c':>6s} {'R200c':>7s} {'M200m':>9s} {'R200m':>7s} {'Gam_med':>7s} {'Gam_mean':>8s} "
      f"{'Rsp/R200m':>10s} {'Rsp(kpc)':>14s} {'Rsp/R200c':>10s}")
rows = {}
for name, M in objs:
    M200m, R200m, R200c, c = m200m_from_m200c(M)
    gmed, gmean = gamma_F10(M, 0, "median"), gamma_F10(M, 0, "mean")
    x1, x2 = rsp_over_r200m(gmean), rsp_over_r200m(gmed)
    rows[name] = (R200c, R200m, x1 * R200m, x2 * R200m)
    print(f"{name:22s} {c:6.2f} {R200c:7.1f} {M200m:9.2e} {R200m:7.1f} {gmed:7.2f} {gmean:8.2f} "
          f"{x1:5.2f}-{x2:4.2f} {x1*R200m:6.0f}-{x2*R200m:6.0f} {x1*R200m/R200c:5.2f}-{x2*R200m/R200c:4.2f}")
print("  (Fakhouri 2010 is calibrated on Millennium halos >~1e10 Msun; below that Gamma is extrapolated)")

print("\n=== C. Milky Way: splashback (Gamma = 0.5 .. 3) against the GKR targets ===")
for M in [1.0e12, 1.2e12, 1.5e12]:
    M200m, R200m, R200c, c = m200m_from_m200c(M)
    vals = [rsp_over_r200m(g) * R200m for g in [0.5, 1, 2, 3]]
    print(f" M200c={M:.1e}: R200c={R200c:.0f} R200m={R200m:.0f} kpc ; R_sp(Gamma=0.5,1,2,3) = "
          + ", ".join(f"{v:.0f}" for v in vals) + " kpc ; 1.4 R200m = %.0f ; 0.6-0.8 R200m = %.0f-%.0f"
          % (1.4 * R200m, 0.6 * R200m, 0.8 * R200m))
print(" targets: Leo II ~233, Leo I ~254 kpc (1240) ; Phoenix 409 +- 23 kpc (Battaglia 2012) ; wall 410-460 kpc")
print(" Deason et al. 2020: second caustic ('edge') 292 +- 61 kpc ~ 0.8 r200m ; outer (splashback) caustic ~1.4 r200m"
      " in their simulations ; MW splashback 'typically ~500 kpc'")

print("\n=== D. z-dependence, Milky Way progenitor (M200c(0) = 1.2e12, median / mean history) ===")
print("   z   M200c(z)  Gamma   R200m   Rsp/R200m   Rsp(phys kpc)  rho_nais(z)/rho_crit(z)")
for kind in ["median", "mean"]:
    zs = np.array([0.0, 0.5, 1.0, 2.0, 3.0])
    Ms = mah(1.2e12, list(zs), kind)
    for z, Mz in zip(zs, Ms):
        M200m, R200m, R200c, c = m200m_from_m200c(Mz, z)
        Gm = gamma_F10(Mz, z, kind)
        x = rsp_over_r200m(Gm, z)
        print(f" {kind:6s} z={z:3.1f} {Mz:9.2e} {Gm:5.2f} {R200m:7.1f} {x:9.3f} {x*R200m:10.0f}"
              f"   {RHO_NAIS0*Ez(z)**2/rhocrit(z):6.2f}")

print("\n=== E. Mean densities around the MW splashback (z = 0), in rho_crit and rho_nais = Pi0/sig*^2 ===")
h = NFW(1.2e12, 0)
M200m, R200m, R200c, c = m200m_from_m200c(1.2e12)
for x in [0.6, 1.0, 1.2, 1.4]:
    R = x * R200m
    Mm = h.M(R)
    rbar = Mm / (4 * np.pi / 3 * R**3)
    print(f" r = {x:.1f} R200m = {R:5.0f} kpc : NFW-extrapolated mean density = {rbar/RHOCRIT0:6.1f} rho_crit = "
          f"{rbar/RHO_NAIS0:5.2f} rho_nais ; local = {h.rho(R)/RHOCRIT0:5.2f} rho_crit = {h.rho(R)/RHO_NAIS0:5.2f} rho_nais")
print(f" rho_nais = {RHO_NAIS0:.0f} Msun/kpc^3 = {RHO_NAIS0/RHOCRIT0:.2f} rho_crit")
