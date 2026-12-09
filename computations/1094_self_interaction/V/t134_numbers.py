"""T1 / T3 / T4 numbers (V, dossier 1094). SI units."""
import numpy as np

hbar = 1.054571817e-34
G = 6.674e-11
c = 2.99792458e8
eV = 1.602176634e-19
kpc = 3.0857e19
Msun = 1.989e30
Gyr = 3.156e16
tH = 13.8 * Gyr
cm2g = 1e-4 / 1e-3          # 1 cm^2/g in m^2/kg = 0.1


def m_kg(m_eV):
    return m_eV * eV / c**2


def a_scat(kappa_kpc2, m_eV):
    """scattering length from kappa = hbar^2 a / (G m^3)"""
    return kappa_kpc2 * kpc**2 * G * m_kg(m_eV)**3 / hbar**2


def sigma_over_m(kappa_kpc2, m_eV):
    return 8 * np.pi * a_scat(kappa_kpc2, m_eV)**2 / m_kg(m_eV)   # m^2/kg


def m_at_sigma(kappa_kpc2, sm_cm2g):
    """mass (eV) giving sigma/m = sm (cm^2/g); sigma/m ∝ kappa^2 m^5"""
    s1 = sigma_over_m(kappa_kpc2, 1.0)
    return (sm_cm2g * cm2g / s1)**0.2


# ---------- T1: healing length / Thomas-Fermi check --------------------------
print("=== T1 ===")
for kap in [0.1, 1e-9]:
    for m_eV in [1e-3, 1e-22]:
        for rho_Msun_pc3 in [0.01, 0.1, 1.0]:
            rho = rho_Msun_pc3 * Msun / (kpc / 1e3)**3
            m = m_kg(m_eV)
            a = a_scat(kap, m_eV)
            xi = hbar / np.sqrt(2 * m * (4 * np.pi * hbar**2 * a / m) * (rho / m))  # hbar/sqrt(2 m g n)
            print(f"kappa={kap:.0e} kpc2 m={m_eV:.0e} eV rho={rho_Msun_pc3} Msun/pc3: a={a:.3e} m, xi={xi:.3e} m = {xi/kpc:.3e} kpc, (xi/sqrt(kappa))^2={(xi/(np.sqrt(kap)*kpc))**2:.2e}, lambda_dB(200km/s)={2*np.pi*hbar/(m*2e5)/kpc:.2e} kpc")

# ---------- T3 ----------------------------------------------------------------
print("\n=== T3 ===")
for kap in [0.1, 2.3e-9, 1.6e-9, 8.8e-10]:
    print(f"kappa={kap:.1e} kpc2: sigma/m(m=1e-3 eV)={sigma_over_m(kap,1e-3)/cm2g:.3e} cm2/g;"
          f" m(sigma/m=1.25)={m_at_sigma(kap,1.25):.3e} eV, m(1)={m_at_sigma(kap,1.0):.3e}, m(0.4)={m_at_sigma(kap,0.4):.3e},"
          f" m(0.1)={m_at_sigma(kap,0.1):.3e} eV")

# ---------- T4 ----------------------------------------------------------------
print("\n=== T4 ===")
V = 2.0e5
sv = V / np.sqrt(2)          # 1D dispersion of SIS


def rho_sis(r):
    return V**2 / (4 * np.pi * G * r**2)


# NFW M200 = 1.2e12, c = 10 (rho_crit with h = 0.674)
H0 = 67.4e3 / (kpc * 1e3)
rho_crit = 3 * H0**2 / (8 * np.pi * G)
M200 = 1.2e12 * Msun
cc = 10.
r200 = (3 * M200 / (4 * np.pi * 200 * rho_crit))**(1 / 3)
rs = r200 / cc
rho_s = M200 / (4 * np.pi * rs**3 * (np.log(1 + cc) - cc / (1 + cc)))
print(f"NFW: r200={r200/kpc:.1f} kpc rs={rs/kpc:.1f} kpc")


def rho_nfw(r):
    x = r / rs
    return rho_s / (x * (1 + x)**2)


def f_occ(rho, m_eV, s=sv):
    m = m_kg(m_eV)
    return rho * (2 * np.pi)**1.5 * hbar**3 / (m**4 * s**3)


def r_th(rho_fun, sm, m_eV, bose, eps=1.0):
    """largest r where rho*(sigma/m)*v*t_H*(1+eps*f) >= 1 (rate decreases outward)"""
    rr = np.logspace(-3, 4, 4000) * kpc
    rho = rho_fun(rr)
    enh = 1 + eps * f_occ(rho, m_eV) if bose else 1.0
    N = rho * sm * sv * tH * enh
    ok = N >= 1
    if not ok.any():
        # density needed
        return 0.0, N[0]
    return rr[ok].max() / kpc, None


kap_max = 2.3e-9   # permissive T2 bound (kpc^2)
for m_eV in [1e-22, 1e-15, 1e-10, 1e-6, 1e-3, m_at_sigma(kap_max, 0.1), m_at_sigma(kap_max, 1.0)]:
    sm = min(sigma_over_m(kap_max, m_eV), 1.0 * cm2g)
    line = f"m={m_eV:.2e} eV sigma/m={sm/cm2g:.2e} cm2/g"
    for name, rf in [("SIS", rho_sis), ("NFW", rho_nfw)]:
        r0, Nmax = r_th(rf, sm, m_eV, False)
        rb, _ = r_th(rf, sm, m_eV, True)
        rb6, _ = r_th(rf, sm, m_eV, True, eps=1e-6)
        f8 = f_occ(rf(8 * kpc), m_eV)
        f200 = f_occ(rf(200 * kpc), m_eV)
        s0 = f"{r0:.3g} kpc" if r0 > 0 else f"none (max N at 1 pc = {Nmax:.1e})"
        line += f" | {name}: r_th(noBose)={s0}, r_th(Bose)={rb:.3g} kpc, r_th(Bose, eps=1e-6)={rb6:.3g} kpc, f(8kpc)={f8:.1e}, f(200kpc)={f200:.1e}"
    print(line)

# minimal m for Bose-enhanced thermalisation out to 50 and 280 kpc (SIS, eps=1)
# rate ∝ rho^2 kappa^2 m  -> scan
for target in [50, 280]:
    for eps in [1.0, 1e-6]:
        ms = np.logspace(-25, -1, 2000)
        good = [m for m in ms if r_th(rho_sis, min(sigma_over_m(kap_max, m), cm2g), m, True, eps)[0] >= target]
        print(f"SIS, kappa={kap_max:.1e}, eps={eps:.0e}: min m for r_th>={target} kpc (Bose) = {good[0] if good else np.nan:.2e} eV")
# Hubble-time collisions without Bose at the largest allowed sigma/m = 1 cm2/g
for sm_c in [1.0, 0.1]:
    for name, rf in [("SIS", rho_sis), ("NFW", rho_nfw)]:
        print(f"no Bose, sigma/m={sm_c} cm2/g: {name} r_th = {r_th(rf, sm_c*cm2g, 1.0, False)[0]:.3g} kpc")
