"""
1123 / V -- complements: tau_eq profile of the uniform normal part, counterflow speed of the bar
heat flux, mass at which the bar-region charge would be non-degenerate, and the m-independent
bound r_L for f_n(R) >= 0.7 at the bar.
"""
import numpy as np
from scipy.optimize import brentq
import v1123_bose as B

RHO_U = B.RHO_U
VC = lambda r: np.interp(np.log(r), np.log(list(B.VC_TAB.keys())), list(B.VC_TAB.values()))
Mt = B.M_law(B.R_EX)
Vol = 4 / 3 * np.pi * (B.R_EX * B.kpc)**3


def global_state(m, e):
    Etot = e * B.sst**2 * Mt * B.Msun
    f = lambda ls2: np.log(1.5 * (B.Z52 / B.Z32) * B.rho_sat(m, 10**ls2) * 10**ls2 * Vol / Etot)
    s2 = 10**brentq(f, 0, 20)
    rn = B.rho_sat(m, s2) / RHO_U           # Msun/pc3
    P = (B.Z52 / B.Z32) * rn * 1e9 * s2 / 1e6   # Msun (km/s)^2 / kpc^3
    return s2 / 1e6, rn, P


print("=" * 100)
print("E1  tau_eq(r) = 2 P_n /(rho_law V^2) for the uniform normal part (global state)")
print("=" * 100)
for m in (1.0, 1.46, 1.8):
    for e in (0.1, 0.3, 1.0):
        s2, rn, P = global_state(m, e)
        row = [f"{r:5.1f}:{2*P/(B.rho_law(r)*1e9*VC(r)**2):8.1e}" for r in (1.1, 6.6, 11, 30, 100, 300)]
        print(f"  m={m:4.2f} e={e:3.1f}: sqrt(kT/m)={np.sqrt(s2):6.1f} km/s | " + " ".join(row))
print("  (uniform pressure: no force inside the law zone; tau_eq is only a measure of the wall load)")

print("\n" + "=" * 100)
print("E2  bar heat flux carried by counterflow of the normal part, v_n = q / (5/2 P_n), r = 5 kpc")
print("=" * 100)
q_obs = 1.47e13 / 1.0227 / (4 * np.pi * 25)   # Msun (km/s)^3/kpc^3, L of 1117 (observed decel.)
for m in (1.0, 1.46, 1.8):
    for e in (0.1, 0.3, 1.0):
        s2, rn, P = global_state(m, e)
        print(f"  m={m:4.2f} e={e:3.1f}: P_n={P:9.2e}  v_n(L_obs)={q_obs/(2.5*P):7.1f} km/s"
              f"  v_n(L_GKR=4 L_obs)={4*q_obs/(2.5*P):7.1f} km/s")
print("  compare: Landau speed of the condensate c_s = 1-11 km/s (1117/V, window masses)")

print("\n" + "=" * 100)
print("E3  mass at which the bar-region charge would be NON-degenerate or mostly normal")
print("=" * 100)
for r, sig in ((6.6, 155.0), (1.6, 179.0), (6.6, 0.5 * 225)):
    rho = B.rho_law(r) * RHO_U
    m_nd = brentq(lambda m: B.nlam3(rho, m, (sig * 1e3)**2) - B.Z32, 0.01, 1e4)
    print(f"  r={r:4.1f} kpc, sigma={sig:5.1f} km/s: n lam^3 < zeta(3/2) needs m > {m_nd:6.1f} eV")
for e in (0.3, 1.0):
    rho = B.rho_law(6.6) * RHO_U
    m07 = brentq(lambda m: B.state_from_e(rho, m, e * B.sst**2)[1] - 0.7, 0.3, 500)
    print(f"  local f_n(6.6 kpc) = 0.7 with e = {e} sigma*^2 needs m = {m07:6.1f} eV")

print("\n" + "=" * 100)
print("E4  m-independent: uniform normal part with f_n >= 0.7 at radius R forces the law to end at r_L")
print("=" * 100)
for R in (1.1, 3.0, 5.1, 6.6, 10.5):
    rn = 0.7 * B.rho_law(R)
    rL = brentq(lambda r: B.rho_law(r) - rn, R, 1e4)
    print(f"  f_n({R:4.1f}) >= 0.7 -> rho_n >= {rn:.2e} Msun/pc3 -> law zone ends at r_L <= {rL:6.2f} kpc")

print("\n" + "=" * 100)
print("E5  agitation needed for the bar-region charge (rho = 0.007-0.0123 Msun/pc3) to be non-degenerate")
print("=" * 100)
for m in (0.3, 1.0, 1.46, 1.8):
    for rho in (0.007, 0.0123):
        s = brentq(lambda x: B.nlam3(rho * RHO_U, m, (x * 1e3)**2) - B.Z32, 1, 1e6)
        print(f"  m={m:4.2f} eV rho={rho:.4f}: n lam^3 < 2.612 needs sqrt(kT/m) > {s:8.0f} km/s "
              f"(= {s/225:5.1f} V ; step sqrt(s*^2+V^2) = 304-334 km/s)")
