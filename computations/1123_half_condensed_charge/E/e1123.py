"""1123 / E -- local degeneracy, normal fraction and bar friction for a half-condensed charge (MW).
Ideal Bose gas, non-relativistic: kTc = 2 pi hbar^2/m (n/zeta(3/2))^(2/3);
below Tc: e = 0.770 (kT/m)(T/Tc)^1.5, f_n = (T/Tc)^1.5; above Tc: classical e = 1.5 kT/m, f_n = 1.
Charge density from the law with McMillan baryons (dossier 1119 E output).
"""
import numpy as np
hbar = 1.0546e-34; eVkg = 1.783e-36; kms = 1e3; sst = 248.0
MSUN_PC3 = 6.77e-20     # kg/m^3
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# R (kpc), rho_c (Msun/pc^3), V_tot (km/s)   -- from 1119/E/out_e1119.txt (disc x1)
MW = [(0.3, 0.4123, 98.9), (1.1, 0.1092, 161.2), (1.6, 0.0725, 181.2), (4.3, 0.02319, 221.9),
      (6.6, 0.01253, 230.5), (8.1, 0.008834, 230.0), (20, 0.001477, 206.5), (50, 2.326e-4, 189.5), (100, 5.817e-5, 183.1)]

def state(m_eV, rho, e):
    m = m_eV * eVkg; n = rho * MSUN_PC3 / m
    kTc = 2 * np.pi * hbar**2 / m * (n / 2.612) ** (2 / 3)
    e_c = 0.770 * kTc / m                 # energy per mass at T = Tc
    e_SI = e * kms**2
    if e_SI < e_c:
        kT = (e_SI * m / 0.770) ** 0.4 * kTc ** 0.6
        fn = (kT / kTc) ** 1.5
    else:
        kT = 2 / 3 * e_SI * m; fn = 1.0
    return kTc / m / kms**2, fn, np.sqrt(kT / m) / kms, kT / (m * (2.998e8) ** 2)

for m_eV in (1e-2, 0.3, 1.0, 1.46, 1.8):
    P(f"\n== m = {m_eV} eV")
    for frac in (0.1, 0.3, 1.0):
        e = frac * sst**2
        P(f"  energy content e = {frac} sigma*^2 = {e:.0f} (km/s)^2")
        for R, rho, V in MW:
            kTcm, fn, sig_n, rel = state(m_eV, rho, e)
            # degeneracy at sigma=V
            m = m_eV * eVkg; n = rho * MSUN_PC3 / m
            lam = np.sqrt(2 * np.pi) * hbar / (m * V * kms)
            D = n * lam**3
            P(f"    R={R:6.1f} kpc  D(sigma=V)={D:9.2e}  sqrt(kTc/m)={np.sqrt(kTcm):9.0f} km/s  f_n={fn:7.2e}  "
              f"sqrt(kT/m)_normal={sig_n:9.0f} km/s ({sig_n/V:6.2f} V)  kT/mc2={rel:.1e}")

# bar friction at corotation, relative to the equal-density warm halo reference (-2.4, 1119-V corrected)
P("\nBar (R_CR = 6.6 kpc): Omega_dot ~ -2.4 x [8 f_c + F_n f_n], F_n = 1 if 0.3 V < sigma_n < 1.5 V, (V/sigma_n)^2 if hotter")
for m_eV in (1e-2, 0.3, 1.0, 1.46, 1.8):
    for frac in (0.1, 0.3, 1.0):
        _, fn, sig_n, _ = state(m_eV, 0.01253, frac * sst**2)
        V = 230.5
        Fn = 1.0 if sig_n < 1.5 * V else (V / sig_n) ** 2
        if sig_n < 0.3 * V: Fn = 8.0
        Om = -2.4 * (8 * (1 - fn) + Fn * fn)
        P(f"  m={m_eV:5} eV e={frac} s*^2: f_n={fn:.2f}, sigma_n={sig_n:.0f} km/s, Omega_dot ~ {Om:.1f}")
open("/home/claude/gkr/dossier_1123/E/out_e1123.txt", "w").write("\n".join(out) + "\n")
