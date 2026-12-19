"""P1 - cosmic Clogston threshold: z-dependence of the selection.
Checks: (0) Pi0 ~ H(z)^2 and rho_nais/rho_crit(z) closed form; (1) ell(z), r_nais(V,z), r_nais/R200;
(2) group/galaxy switch in inherited NFW halos vs z (coexistence with the charge-field cost);
(3) claim 'a galaxy of > ~50 km/s polarises at z >~ 7' with Fakhouri+2010 mean MAH.
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1229/V')
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from lib1229 import *

print("=== (0) penalty and birth density ===")
for z in [0, 1, 2, 7]:
    print(f"z={z}: Pi0 = {PI0_SI(z):.3e} J/m3 ; Pi0/Pi0(0) = {PI0_SI(z)/PI0_SI(0):.3f} ; E^2 = {Ez(z)**2:.3f}")
ratio = 1.5 * LKH * C_KMS**2 / SIGS**2
print("rho_nais/rho_crit(z) closed form 3 lam_kh c^2/(2 sig*^2) =", ratio)
print("numeric Pi0/(sig*^2 rho_crit) z=0,3 :", Pi0(0) / SIGS**2 / rhocrit(0), Pi0(3) / SIGS**2 / rhocrit(3))
for Oc in [0.262, 0.2642]:
    print(f"  Omega_c={Oc}: threshold/mean charge today = {ratio/Oc:.2f}, high-z floor (Om/Oc)*ratio = {ratio*OM/Oc:.2f}")
# exact high-z floor of E^2/(1+z)^3 with radiation
Orad = 9.1e-5
zz = np.logspace(-2, 4, 20000)
fl = (OM * (1 + zz)**3 + OL + Orad * (1 + zz)**4) / (1 + zz)**3
print("  min_z E^2/(1+z)^3 (with radiation) =", fl.min(), "at z =", zz[fl.argmin()], "-> floor", ratio * fl.min() / 0.262)

print("\n=== (1) coherence length, birth radius (SIS, no field cost) ===")
ell0 = np.sqrt(KU / PI0)
print(f"ell0 = {ell0:.1f} kpc ; Vinf = {V_inf():.2f} km/s")
for z in [0, 1, 2, 3, 7, 10]:
    print(f"z={z:>2}: E={Ez(z):6.3f}  ell={ell0/Ez(z):6.1f} kpc   r_nais(V=25)={25/V_inf()*ell0/(np.pi*np.sqrt(2))/Ez(z):6.1f} kpc"
          f"   r_nais(V=200)={200/V_inf()*ell0/(np.pi*np.sqrt(2))/Ez(z):7.1f} kpc")
k = (2 / 3) * SIGS / (np.sqrt(LKH) * C_KMS)
print(f"r_nais = k V/H with k = (2/3) sig*/(sqrt(lam_kh) c) = {k:.4f} (1/pi = {1/np.pi:.4f}); r_nais/R200 (SIS, V=V200) = {10*k:.3f}")
print(f"  with charge only (f_c = 1-f_b = {1-FB:.3f}): {10*k*np.sqrt(1-FB):.3f}")
for c in [4, 7, 10]:
    H = NFW(1e11, 0, c=c)
    f = lambda r: (1 - FB) * H.rho(r) - Pi0(0) / SIGS**2
    rn = brentq(f, H.rs * 0.01, H.R200 * 20)
    print(f"  NFW c={c}: r_nais/R200 (no field cost) = {rn/H.R200:.3f}  (same at any z and M for fixed c)")

print("\n=== (2) group/galaxy switch versus z (coexistence, charge-field cost, NFW + DM14) ===")
def coex_outer(H, z):
    r = np.logspace(np.log10(H.rs * 0.02), np.log10(H.R200 * 6), 3000)
    qc = G * (1 - FB) * H.M(r) / r**2
    ok = (SIGS**2 * (1 - FB) * H.rho(r) > Pi0(z) / 2 + U1(np.minimum(qc, A0)) / FOURPIG) & (qc < A0)
    return r[ok].max() if ok.any() else 0.0
for z in [0.0, 0.5, 1.0, 2.0, 3.0]:
    line = []
    for M500 in [3e12, 5e12, 8e12, 1.2e13, 2e13, 2.5e13]:
        H = nfw_from_M500(M500, z); R5 = H.R_delta(500)
        line.append(f"{M500:.1e}:{coex_outer(H, z)/R5:5.2f}")
    print(f"z={z}: r_coex/R500 ->", "  ".join(line))
# mass at which the preferred region shrinks to 0.24 R500 and vanishes
def M_at(z, target):
    def f(lm):
        H = nfw_from_M500(10**lm, z); return coex_outer(H, z) / H.R_delta(500) - target
    return 10**brentq(f, 11.0, 14.5, xtol=1e-4)
print(" z   M500(r=1.9R500)  M500(r=0.24R500)  V200 at 0.24  E(z)*M(0.24)")
M024_0 = None
for z in [0.0, 0.5, 1.0, 2.0, 3.0]:
    m19 = M_at(z, 1.9); m024 = M_at(z, 0.24)
    if M024_0 is None: M024_0 = m024
    H = nfw_from_M500(m024, z)
    print(f"{z:3.1f}   {m19:.2e}        {m024:.2e}        {H.V200:6.1f}      {Ez(z)*m024:.2e}")

print("\n=== (3) when does the main progenitor cross the polarisation threshold? ===")
H0_GYR = H0 / 977.79
def Mdot(M, z): return 46.1e9 * (M / 1e12)**1.1 * (1 + 1.11 * z) * Ez(z)    # Msun/Gyr, Fakhouri+10 mean
def mah(M0, zmax=12):
    zs = np.linspace(0, zmax, 1201)
    sol = solve_ivp(lambda z, M: [-Mdot(M[0], z) / ((1 + z) * Ez(z) * H0_GYR)], [0, zmax], [M0], t_eval=zs, rtol=1e-8, atol=1.0)
    return sol.t, sol.y[0]
for Vmax0 in [30, 50, 80, 150]:
    M0 = brentq(lambda lm: NFW(10**lm, 0).Vmax() - Vmax0, 8, 13.5)
    zs, Ms = mah(10**M0)
    Vm = np.array([NFW(M, z).Vmax() for M, z in zip(Ms, zs)])
    out = []
    for Vc in [23, 25, 27, 31]:
        idx = np.where(Vm < Vc)[0]
        out.append(f"V={Vc}: z={zs[idx[0]]:.1f} (M/M0={Ms[idx[0]]/Ms[0]:.3f})" if len(idx) else f"V={Vc}: never")
    print(f"Vmax0={Vmax0:>3} km/s (M200={10**M0:.2e}):", " ; ".join(out))
