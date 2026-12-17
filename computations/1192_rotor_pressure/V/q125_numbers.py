"""Numbers for Q1 (counter-example), Q2 (density overlap of plateaux) and
Q5 (degeneracy of a charge at sigma^2 = V_f^2/2)."""
import numpy as np
from core import G, A0

KPC = 3.0856776e19
GYR = 3.15576e16
MSUN = 1.98847e30
KMS2_KPC = 1e6 / KPC            # (km/s)^2/kpc in m/s^2

print("=== Q2: plateau densities rho = V^2/(4 pi G r^2), r in [3 r_b, 300 kpc]")
rows = []
for V in [50.0, 100.0, 200.0, 300.0]:
    Mb = V**4 / (G * A0)
    rb = np.sqrt(G * Mb / A0)
    r_in, r_out = 3 * rb, 300.0
    rho_hi = V**2 / (4 * np.pi * G * r_in**2)
    rho_lo = V**2 / (4 * np.pi * G * r_out**2)
    rows.append((V, rho_lo, rho_hi))
    print(f"V_f={V:5.0f}  M_b={Mb:.2e}  r_b={rb:6.2f} kpc  plateau rho in [{rho_lo:.2e}, {rho_hi:.2e}] Msun/kpc^3"
          f"  required c_s^2 = V^2/2 = {V*V/2:.0f} (km/s)^2")
print("pairwise overlaps (both plateaux contain the same rho, a barotrope would need two c_s^2):")
for i in range(len(rows)):
    for j in range(i + 1, len(rows)):
        lo = max(rows[i][1], rows[j][1]); hi = min(rows[i][2], rows[j][2])
        print(f"  V={rows[i][0]:.0f} & V={rows[j][0]:.0f}: overlap {'[%.2e, %.2e]' % (lo, hi) if lo < hi else 'none'}")

print("\n=== Q1: counter-example, friction relative to a 'vacuum frame', a = U/tau")
for U, what in [(200.0, "satellite orbiting the host (host vacuum frame)"),
                (600.0, "MW halo vs CMB frame (Local Group motion)")]:
    for tau in [0.1, 1.0, 10.0]:
        a_ms2 = U * 1e3 / (tau * GYR)
        a_kpc = a_ms2 / KMS2_KPC
        print(f"  {what:45s} U={U:4.0f} km/s tau={tau:5.1f} Gyr: a = {a_ms2:.2e} m/s^2 = {a_kpc:7.1f} (km/s)^2/kpc"
              f" = {a_ms2/1.132e-10:.3f} a0")
for r, V in [(75.0, 200.0), (300.0, 200.0)]:
    print(f"  compare: V^2/r at r={r} kpc (V={V}) = {V*V/r:.1f} (km/s)^2/kpc")
sig, r12 = 10.0, 0.3
print(f"  dSph internal field at r_1/2: 3 sigma^2/r_1/2 = {3*sig**2/r12:.0f} (km/s)^2/kpc")

print("\n=== Q5: degeneracy n lambda^3 of a charge at sigma^2 = V_f^2/2 (rho = V_f^2/(4 pi G r^2))")
h = 6.62607015e-34; c = 2.99792458e8; eV = 1.602176634e-19
for V in [50.0, 200.0]:
    sig = V / np.sqrt(2) * 1e3
    for r in [10.0, 100.0, 500.0]:
        rho = V**2 / (4 * np.pi * G * r**2) * MSUN / KPC**3     # kg/m^3
        for m_eV in [1e-3, 6e-3, 1.2e-2]:
            m = m_eV * eV / c**2
            lam = h / (m * sig)
            print(f"  V_f={V:4.0f} r={r:6.1f} kpc m={m_eV:.1e} eV: n lambda^3 = {rho/m*lam**3:.2e}")
    # mass below which n lambda^3 < 1 at r=500 kpc (n lambda^3 ~ m^-4)
    rho = V**2 / (4 * np.pi * G * 500.0**2) * MSUN / KPC**3
    m1 = 1e-3 * eV / c**2
    q = rho / m1 * (h / (m1 * sig))**3
    print(f"  V_f={V}: n lambda^3 < 1 at 500 kpc requires m < {1e-3 * q**-0.25:.2e} eV")
