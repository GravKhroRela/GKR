"""
Dossier 1117 / E -- energy budget of condensation: does the charge end at rest?

Order-of-magnitude analytic model (labels in ANALYTIQUE.md).
Charge at the law in the flat region: rho = V^2/(4 pi G r^2).
Bose gas, non-relativistic below T_c (checked: kT/mc^2 <~ 0.07 at worst):
  k T_c = (2 pi hbar^2/m) (n/zeta(3/2))^(2/3)
  normal fraction f_n = (T/T_c)^(3/2), energy per unit mass e = 0.770 (kT/m) f_n
Escape depth eps_b = sigma*^2 + V^2 (1111). Optical-depth radius
r1 = (sigma/m) V^2/(4 pi G); leak time t_leak = 0.6 r1 / <v> (1111 V, diffusive).
Cooling power per unit mass:
  Lambda = f_n (eps_b + 2kT/m) exp(-eta) / t_leak,  eta = m eps_b / kT
  (tail above eps_b of a Maxwellian cloud; for kT >> m eps_b it tends to ~e/t_leak)
Steady state under heating: P_in = Lambda(T).
"""
import numpy as np
from scipy.optimize import brentq

G = 6.674e-11; c = 2.998e8; hbar = 1.0546e-34; eV = 1.602e-19
Msun = 1.989e30; pc = 3.086e16; kpc = 1e3 * pc; Gyr = 3.156e16; kms = 1e3
sst = 248e3
z32, z52 = 2.612, 1.341
out = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    out.append(s)


def mass(m_eV):
    return m_eV * eV / c**2


def sig_m(m_eV):  # m^2/kg  (1.48e15 (m/eV)^5 cm^2/g)
    return 1.48e15 * m_eV**5 * 0.1


def rho_law(V, r):
    return V**2 / (4 * np.pi * G * r**2)


def kTc(m_eV, rho):
    m = mass(m_eV)
    n = rho / m
    return 2 * np.pi * hbar**2 / m * (n / z32) ** (2 / 3)


def state_from_e(m_eV, rho, e):
    """T (as kT in J), f_n for energy per unit mass e held by the normal cloud."""
    m = mass(m_eV); Tc = kTc(m_eV, rho)
    # e = 0.770 (kT/m) (kT/kTc)^1.5  ->  kT = (e m / 0.770)^(2/5) kTc^(3/5)
    kT = (e * m / 0.770) ** 0.4 * Tc ** 0.6
    return kT, (kT / Tc) ** 1.5, Tc


def t_leak(m_eV, V, kT):
    m = mass(m_eV)
    r1 = sig_m(m_eV) * V**2 / (4 * np.pi * G)
    vbar = np.sqrt(8 * kT / (np.pi * m))
    vbar = min(vbar, 0.5 * c)
    return 0.6 * r1 / vbar, r1


def Lam(m_eV, rho, V, kT):
    m = mass(m_eV); eps_b = sst**2 + V**2
    Tc = kTc(m_eV, rho)
    fn = (kT / Tc) ** 1.5
    eta = m * eps_b / kT
    tl, _ = t_leak(m_eV, V, kT)
    return fn * (eps_b + 2 * kT / m) * np.exp(-eta) / tl, fn, eta, tl


GAL = {"MW V=175": 175e3, "naine V=50": 50e3}
MS = [6e-3, 1e-2, 1.2e-2]

P("=== Q1: closed equilibrium after condensation (all heat in the normal cloud) ===")
for name, V in GAL.items():
    eps_b = sst**2 + V**2
    rlist = (10, 50, 100) if V > 1e5 else (1, 5, 20)
    for m_eV in MS:
        for r_kpc in rlist:
            rho = rho_law(V, r_kpc * kpc)
            for lab, e in (("herite 0.75V^2", 0.75 * V**2), ("latente 0.7s*^2", 0.7 * sst**2),
                           ("paroi s*^2+0.75V^2", sst**2 + 0.75 * V**2)):
                kT, fn, Tc = state_from_e(m_eV, rho, e)
                m = mass(m_eV)
                v_th = np.sqrt(3 * kT / m)
                # if all escapes carry ~ eps_b + 2kT/m: evaporated mass fraction
                f_ev = e / (eps_b + 2 * kT / m)
                P(f" {name} m={m_eV:g} r={r_kpc}kpc {lab:20s}: kTc/mc2={Tc/(m*c**2):.2e} "
                  f"kT/mc2={kT/(m*c**2):.2e} f_n={fn:.2e} v_th/c={v_th/c:.3f} "
                  f"f_ev~{f_ev:.1e}")

P("\n=== Q2: speed of the cascade (C12 collisions hot quantum + condensate) ===")
for name, V in GAL.items():
    rlist = (10, 50, 200) if V > 1e5 else (1, 5, 50)
    for m_eV in MS:
        for r_kpc in rlist:
            rho = rho_law(V, r_kpc * kpc)
            kT, fn, Tc = state_from_e(m_eV, rho, 0.75 * V**2)
            m = mass(m_eV)
            vbar = np.sqrt(8 * kT / (np.pi * m))
            G12 = rho * sig_m(m_eV) * vbar               # hot quantum on condensate
            Gnn = fn * G12                               # conservative: hot on hot only
            ndoub = np.log2((kT / m) / V**2)
            P(f" {name} m={m_eV:g} r={r_kpc}kpc: 1/G12={1/G12/Gyr*1e9:.2e} yr, "
              f"1/Gnn={1/Gnn/Gyr:.2e} Gyr, doublings V^2->kT/m={ndoub:.1f}, "
              f"conservative cascade={ndoub/Gnn/Gyr:.2e} Gyr, mfp={1/(rho*sig_m(m_eV))/pc:.2e} pc")

P("\n=== Q3: end of evaporative cooling without heating (cooling time = 10 Gyr) ===")
for name, V in GAL.items():
    rlist = (10, 50, 100) if V > 1e5 else (1, 5, 20)
    for m_eV in MS:
        for r_kpc in rlist:
            rho = rho_law(V, r_kpc * kpc)
            m = mass(m_eV)
            def g(lkT):
                kT = 10**lkT
                L, fn, eta, tl = Lam(m_eV, rho, V, kT)
                e = 0.770 * kT / m * fn
                return np.log(e / L / (10 * Gyr))
            lo, hi = np.log10(m * V**2 * 1e-3), np.log10(m * c**2 * 0.1)
            try:
                lkT = brentq(g, lo, hi)
                kT = 10**lkT
                L, fn, eta, tl = Lam(m_eV, rho, V, kT)
                e = 0.770 * kT / m * fn
                P(f" {name} m={m_eV:g} r={r_kpc}kpc: stop at eta={eta:.1f}, sqrt(kT/m)={np.sqrt(kT/m)/kms:.0f} km/s, "
                  f"f_n={fn:.1e}, e_left/V^2={e/V**2:.1e}, tau_eq=4e/3V^2={4*e/(3*V**2):.1e}, "
                  f"condensate={1-fn:.10f}")
            except ValueError:
                P(f" {name} m={m_eV:g} r={r_kpc}kpc: no root (g(lo)={g(lo):.2f}, g(hi)={g(hi):.2f})")

P("\n  quantum zero point: ground-state velocity spread hbar/(m r) and de Broglie length hbar/(m V)")
for m_eV in MS:
    m = mass(m_eV)
    P(f"   m={m_eV:g}: hbar/(m*10kpc)={hbar/(m*10*kpc):.1e} m/s ; hbar/(m*175km/s)={hbar/(m*175e3):.2e} m")

P("\n=== Q4: steady state under heating by the baryons (P_in = Lambda) ===")
# heating rates per unit charge mass, (km/s)^2/Gyr  [Ca, see ANALYTIQUE.md]
I_bar = 1.9e10 * (5.0)**2 / 5                    # Msun kpc^2
P_bar = I_bar * 40 * 20 / (175**2 * 20 / 4.30e-6)  # Omega_p |dOmega/dt| I / M_c(20 kpc)
CASES = [
    ("MW bar (1115 torque), r=10 kpc", 175e3, 10, P_bar),
    ("MW mean accretion, r=100 kpc", 175e3, 100, 430.0),
    ("LMC sinking (2 Gyr), r=70 kpc", 175e3, 70, 2.0e3),
    ("major merger (1 Gyr), r=50 kpc", 175e3, 50, 3.0e4),
    ("dwarf feedback, r=1 kpc", 50e3, 1, 0.03 * 50**2),
]
P(f"  P_bar = {P_bar:.0f} (km/s)^2/Gyr")
for lab, V, r_kpc, Pin in CASES:
    rho = rho_law(V, r_kpc * kpc)
    Pin_SI = Pin * kms**2 / Gyr
    for m_eV in MS:
        m = mass(m_eV)
        f = lambda lkT: np.log(Lam(m_eV, rho, V, 10**lkT)[0] / Pin_SI)
        lkT = brentq(f, np.log10(m * V**2 * 1e-3), np.log10(m * c**2 * 0.2))
        kT = 10**lkT
        L, fn, eta, tl = Lam(m_eV, rho, V, kT)
        e = 0.770 * kT / m * fn
        P(f"  {lab:34s} m={m_eV:g}: P_in={Pin:.0f}, eta={eta:.2f}, t_leak={tl/Gyr:.2f} Gyr, "
          f"e_ss/V^2={e/V**2:.1e}, tau_eq={4*e/(3*V**2):.1e}, f_n={fn:.1e}, v_th/c={np.sqrt(3*kT/m)/c:.3f}")

P("\n=== Q5: outside the window ===")
for m_eV in (3e-3, 2e-2, 5e-2):
    for name, V in GAL.items():
        kT, fn, Tc = state_from_e(m_eV, rho_law(V, (10 if V > 1e5 else 1) * kpc), 0.75 * V**2)
        tl, r1 = t_leak(m_eV, V, kT)
        r_ex = 360 * kpc if V > 1e5 else 100 * kpc
        P(f"  m={m_eV:g} {name}: tau_core=r1/r_ex={r1/r_ex:.2g}, t_leak={tl/Gyr:.2g} Gyr, "
          f"f_n={fn:.1e}, sqrt(kT/m)={np.sqrt(kT/mass(m_eV))/kms:.0f} km/s (hot cloud: sigma/V={np.sqrt(kT/mass(m_eV))/V:.0f})")
# degeneracy: occupation number at v ~ V for heavier m (where would the gas stop being degenerate?)
P("  degeneracy f_occ = 6 pi^2 n (hbar/(m V))^3 at MW 10 kpc:")
for m_eV in (1e-2, 1.8, 10, 30, 100):
    m = mass(m_eV); n = rho_law(175e3, 10 * kpc) / m
    P(f"   m={m_eV:g} eV: f_occ={6*np.pi**2*n*(hbar/(m*175e3))**3:.1e}")

open("/home/claude/gkr/dossier_1117/E/out_e1117.txt", "w").write("\n".join(out) + "\n")
