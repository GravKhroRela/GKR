"""
1111 / V -- T4, T5, T6 numbers (order-of-magnitude, labelled in RAPPORT_V.md).

Model of a polarized domain (lambda = 1, sharp wall):
  - condensate at the law, deep-MOND isothermal: rho_law = V^2/(4 pi G r^2) for r < r_ex
  - domain = SIS of mean density 12.6 rho_bar_c (coexistence) -> R_w
  - escape barrier from the bottom of the flat zone: eps_b = sigma*^2 + V^2
    (latent step + Newtonian escape from the wall, SIS domain)
  - contact cross-section of 1096: sigma/m = 1.48e15 (m/eV)^5 cm^2/g
Normal (thermal) component: saturated ideal Bose gas, relativistic kinematics,
particles only (antiparticles need kT >~ m c^2, never reached in the window).
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

G = 6.674e-11; c = 2.998e8; hbar = 1.0546e-34; eV = 1.602e-19; kB = 1.381e-23
Msun = 1.989e30; pc = 3.086e16; kpc = 1e3 * pc; Mpc = 1e6 * pc; Gyr = 3.156e16
a0 = 1.132e-10; sst = 248e3; kappa = 0.1 * kpc**2
rho_crit = 2.775e11 * 0.674**2 * Msun / Mpc**3
rho_bar_c = 0.26 * rho_crit
t_age = 10 * Gyr


def sig_m(m_eV):  # m^2/kg
    return 1.48e15 * m_eV**5 * 0.1


def mass(m_eV):
    return m_eV * eV / c**2


# ---------- relativistic saturated Bose gas (mu = m c^2) ----------
def _I(fun, th):
    # integrals over s = p/(m c); x = (sqrt(1+s^2)-1)/th
    def integrand(s):
        x = (np.sqrt(1 + s * s) - 1) / th
        if x > 700:
            return 0.0
        return fun(s) / np.expm1(x) if x > 0 else 0.0
    smax = np.sqrt((1 + 60 * th) ** 2 - 1)
    pts = [np.sqrt((1 + th) ** 2 - 1)]
    return quad(integrand, 1e-12, smax, points=pts, limit=400, epsabs=0, epsrel=1e-9)[0]


def normal_gas(m_eV, th):
    """number density, energy density (kinetic), mean flux-weighted energy, mean speed"""
    m = mass(m_eV)
    pref = (m * c / hbar) ** 3 / (2 * np.pi**2)
    E = lambda s: m * c**2 * (np.sqrt(1 + s * s) - 1)
    v = lambda s: c * s / np.sqrt(1 + s * s)
    n = pref * _I(lambda s: s * s, th)
    u = pref * _I(lambda s: s * s * E(s), th)
    nflux = _I(lambda s: s * s * v(s), th)
    eflux = _I(lambda s: s * s * v(s) * E(s), th)
    vmean = nflux / _I(lambda s: s * s, th)
    return n, u, eflux / nflux, vmean


def equilibrium(m_eV, rho_box, e_ex):
    """T such that u_n(T) = rho_box * e_ex (all excess energy in the normal gas)."""
    m = mass(m_eV)
    target = rho_box * e_ex
    f = lambda lth: np.log(normal_gas(m_eV, 10**lth)[1] / target)
    lth = brentq(f, -14, 3, xtol=1e-6)
    th = 10**lth
    n, u, eflux, vmean = normal_gas(m_eV, th)
    return th, m * n / rho_box, eflux, vmean


def f_ev_hot(m_eV, rho_box, e_ex, eps_b, eta_stop=10.0, npts=60):
    """mass fraction evaporated if every escapee carries eps_b + (flux-mean kinetic
    energy at the current T); integrate dU from T0 down to kT = eps_b m / eta_stop."""
    m = mass(m_eV)
    th0, fn0, _, _ = equilibrium(m_eV, rho_box, e_ex)
    th_stop = eps_b / c**2 / eta_stop
    if th0 <= th_stop:
        return 0.0, 1.0, th0, fn0
    ths = np.geomspace(th_stop, th0, npts)
    us = np.array([normal_gas(m_eV, t)[1] for t in ths])
    ef = np.array([normal_gas(m_eV, t)[2] for t in ths])
    dU = np.diff(us)
    eps_esc = m * eps_b + 0.5 * (ef[1:] + ef[:-1])
    frac = np.sum(dU / eps_esc) * m / rho_box
    left = us[0] / us[-1]  # energy fraction left when escape freezes out
    return frac, left, th0, fn0


def gal(name, V, r_ex):
    Mb = V**4 / (G * a0)
    Rw = np.sqrt(3 * V**2 / (4 * np.pi * G * 12.6 * rho_bar_c))
    Mc = V**2 * r_ex / G
    rho_core = 3 * Mc / (4 * np.pi * r_ex**3)   # mean law density inside r_ex
    Mdom = V**2 * Rw / G
    rho_dom = 3 * Mdom / (4 * np.pi * Rw**3)
    return dict(name=name, V=V, r_ex=r_ex, Mb=Mb, Rw=Rw, Mc=Mc, rho_core=rho_core,
                rho_dom=rho_dom, Mdom=Mdom)


GALS = [gal("MW-like V=175", 175e3, 360 * kpc), gal("dwarf V=50", 50e3, 100 * kpc)]
MS = [2e-3, 4e-3, 6e-3, 1e-2, 1.5e-2, 3e-2, 0.1, 0.3, 1.0, 1.8]


def main():
    for gx in GALS:
        V = gx["V"]; r_ex = gx["r_ex"]; Rw = gx["Rw"]
        eps_b = sst**2 + V**2
        print(f"\n######## {gx['name']}: M_b={gx['Mb']/Msun:.2e} Msun, r_ex={r_ex/kpc:.0f} kpc, "
              f"R_w={Rw/Mpc:.2f} Mpc, M_c(r_ex)={gx['Mc']/Msun:.2e}, eps_b=({np.sqrt(eps_b)/1e3:.0f} km/s)^2")
        cases = {"herite 0.75V^2": 0.75 * V**2, "1110: 0.7 s*^2": 0.7 * sst**2,
                 "paroi s*^2+0.75V^2": sst**2 + 0.75 * V**2}
        print("  Scenario A (escape at threshold): f_ev in [e/(1.5 eps_b), e/eps_b]:")
        for k, e in cases.items():
            print(f"    {k:22s}: e/eps_b = {e/eps_b:.3f} -> f_ev = {e/(1.5*eps_b):.2f}-{min(e/eps_b,1):.2f}")
        # wall-entered charge coming from a bound orbit outside (binding ~ V^2):
        print(f"    retention of wall-entered charge at threshold: x <= V^2/eps_b = {V**2/eps_b:.3f}")
        # virial: trapped heat vs force available from baryons alone, at r_ex
        for k, e in cases.items():
            ratio = 2 * e * r_ex / (G * gx["Mb"])
            print(f"    virial: needed/available inward force at r_ex for '{k}': {ratio:.0f}")
        print("  m(eV) | sig/m(cm2/g) | r1(kpc) tau_core | box | e-case | kT/mc2 | f_n0 | <v>/c "
              "| f_ev(hot) | t_leak(Gyr) | tau_shell(0.1Mc)")
        for m_eV in MS:
            sm = sig_m(m_eV)
            r1 = sm * V**2 / (4 * np.pi * G)
            tau_core = r1 / r_ex
            Sig_sh = 0.1 * gx["Mc"] / (4 * np.pi * Rw**2)
            tau_sh = sm * Sig_sh
            for box, rho_box in (("core", gx["rho_core"]), ("dom", gx["rho_dom"])):
                for k, e in cases.items():
                    if k.startswith("1110"):
                        continue
                    fev, left, th0, fn0 = f_ev_hot(m_eV, rho_box, e, eps_b)
                    _, _, _, vmean = normal_gas(m_eV, th0)
                    t_leak = 0.6 * r1 / vmean / Gyr
                    print(f"  {m_eV:6.3g} | {sm*10:9.2e} | {r1/kpc:9.3g} {tau_core:8.2g} | {box:4s} | "
                          f"{k[:6]:6s} | {th0:8.2e} | {fn0:8.2e} | {vmean/c:6.3f} | {fev:8.2e} "
                          f"| {t_leak:9.2e} | {tau_sh:8.2g}")

    # ---------------- T5: microscopic rates at the MW law density ----------------
    print("\n######## T5 rates (MW-like, V=175 km/s)")
    V = 175e3; Mb = V**4 / (G * a0)
    for r_kpc in (10, 50, 200):
        r = r_kpc * kpc
        rho = V**2 / (4 * np.pi * G * r**2)
        cs2 = 4 * np.pi * G * kappa * rho
        v = V
        print(f" r={r_kpc} kpc: rho={rho/(Msun/pc**3):.2e} Msun/pc3, c_s={np.sqrt(cs2)/1e3:.2f} km/s, "
              f"weak-turbulence c_s^2/v^2={cs2/v**2:.1e}")
        for m_eV in (2e-3, 1e-2, 0.1, 1.8):
            m = mass(m_eV)
            n = rho / m
            sig = sig_m(m_eV) * m
            f_occ = 6 * np.pi**2 * n * (hbar / (m * v))**3
            G0 = n * sig * v
            Gkin = G0 * f_occ
            wnl = m * cs2 / hbar
            # gravitational (Levkov+2018) for comparison, b=0.7, Lambda=ln(m v R/hbar)
            Lam = np.log(m * v * r / hbar)
            tau_gr = 0.7 * np.sqrt(2) / (12 * np.pi**3) * m**3 * v**6 / (G**2 * rho**2 * hbar**3 * Lam)
            print(f"   m={m_eV:g}: f={f_occ:.1e}, 1/(n s v)={1/G0/Gyr:.1e} Gyr, "
                  f"tau_kin=1/(n s v f)={1/Gkin:.1e} s, Gkin/w_nl={Gkin/wnl:.1e}, "
                  f"tau_grav(Levkov)={tau_gr/Gyr:.1e} Gyr")
    # macroscopic: Newtonian free fall of baryons and local oscillator
    print(" macroscopic restructuring times (MW-like):")
    for r_kpc in (10, 20, 50, 100, 150, 200, 300):
        r = r_kpc * kpc
        tN = np.sqrt(r**3 / (G * Mb))
        g = V**2 / r
        w_par = np.sqrt(2 * g / a0) * V / r   # (w/Omega)^2 = g_N/g * 2 ~ 2 g/a0 (deep)
        print(f"   r={r_kpc:4d} kpc: t_N=sqrt(r^3/GM_b)={tN/Gyr:6.2f} Gyr, "
              f"1/w_par={1/w_par/Gyr:6.2f} Gyr, P_par={2*np.pi/w_par/Gyr:6.1f} Gyr, "
              f"orbit={2*np.pi*r/V/Gyr:5.2f} Gyr")

    # ---------------- T6: angular momentum ----------------
    print("\n######## T6 angular momentum (MW-like)")
    lam = 0.035; Rvir = 250 * kpc; r_ex = 360 * kpc; V = 175e3
    Lspec = lam * np.sqrt(2) * V * Rvir          # Bullock lambda'
    Om = Lspec / ((2 / 9) * r_ex**2)               # rigid rotation of SIS within r_ex
    for r_kpc in (10, 30, 50, 100, 200, 360):
        vr = Om * r_kpc * kpc
        print(f"   rigid rotation: r={r_kpc} kpc v_rot={vr/1e3:.1f} km/s, (v_rot/V)^2={(vr/V)**2:.4f}")
    for m_eV in (2e-3, 1e-2, 1.8):
        m = mass(m_eV)
        Nv = Om * r_ex**2 * m / hbar
        nv = m * Om / (np.pi * hbar)
        print(f"   m={m_eV:g}: vortices N_v ~ {Nv:.1e}, spacing {1/np.sqrt(nv):.2e} m")
    # differential rotation (inherited v_rot ~ const) needs vortex density ~ 1/r: ok
    print(f"   L carried by evaporation of f_ev with specific L <= Omega r_ex^2: "
          f"fraction <= f_ev * {(Om*r_ex**2)/Lspec:.1f}")


if __name__ == "__main__":
    main()
