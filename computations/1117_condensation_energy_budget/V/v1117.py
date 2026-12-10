"""
1117 / V -- energy budget of the condensation: does the charge really end at rest?
Analytic estimates (order of magnitude), numbers printed for RAPPORT_V.md.

Model (same as 1111/V, re-derived independently where needed):
  - law zone: rho = V^2/(4 pi G r^2), r < r_ex (MW 360 kpc, dwarf 100 kpc)
  - barrier eps_b = sigma*^2 + V^2 (latent step + Newtonian exit from the wall)
  - contact cross-section sigma/m = 1.48e15 (m/eV)^5 cm^2/g  (kappa_op, "opacity")
  - normal component: saturated ideal Bose gas, non-relativistic formulas
    (kT/mc^2 <= 0.07 in all cases used; relativistic speeds checked)
  - optical depth of the SIS from r outwards: tau(r) = r1/r, r1 = kappa_op V^2/(4 pi G)
Sections: Q1 budget, Q2 cascade times, Q3 final state, Q4 steady heating
(heat-flux 'Eddington' ratio), Q5 outside the window.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import zeta

G = 6.674e-11; c = 2.998e8; hbar = 1.0546e-34; eV = 1.602e-19
Msun = 1.989e30; pc = 3.086e16; kpc = 1e3 * pc; Gyr = 3.156e16
a0 = 1.132e-10; sst = 248e3; t_age = 10 * Gyr
Z32, Z52 = zeta(1.5), zeta(2.5)
GKPC = 4.30e-6  # G in kpc (km/s)^2 / Msun
UNIT_L = Msun * 1e6 / Gyr  # 1 Msun (km/s)^2 / Gyr in W


def mass(m_eV):
    return m_eV * eV / c**2


def kop(m_eV):  # sigma/m in m^2/kg
    return 1.48e15 * m_eV**5 * 0.1


def lam_T(m, kT):  # (m kT / 2 pi hbar^2)^(3/2)
    return (m * kT / (2 * np.pi * hbar**2)) ** 1.5


def n_normal(m, kT):
    return Z32 * lam_T(m, kT)


def u_normal(m, kT):  # energy density J/m^3
    return 1.5 * Z52 * lam_T(m, kT) * kT


def vbar(m, kT):
    return np.sqrt(8 * kT / (np.pi * m))


def kT_from_u(m, u):
    return brentq(lambda lk: np.log(u_normal(m, 10**lk) / u), -60, -5)


def v_rel(Ek_per_mass):  # speed from kinetic energy per unit mass (relativistic)
    gam = 1 + Ek_per_mass / c**2
    return c * np.sqrt(1 - 1 / gam**2)


GAL = {"MW V=175": dict(V=175e3, r_ex=360 * kpc), "naine V=50": dict(V=50e3, r_ex=100 * kpc)}
WINDOW = [4e-3, 6e-3, 1e-2, 1.2e-2, 1.5e-2, 3e-2]


def rho_law(V, r):
    return V**2 / (4 * np.pi * G * r**2)


def header(s):
    print("\n" + "=" * 100 + "\n" + s + "\n" + "=" * 100)


# ----------------------------------------------------------------------------- Q1
def q1():
    header("Q1  exact budget  e = f_ev <eps_esc> + e_res   (per unit mass, from the bottom mu)")
    for name, gp in GAL.items():
        V, r_ex = gp["V"], gp["r_ex"]
        eb = sst**2 + V**2
        rho_core = 3 * (V**2 * r_ex / G) / (4 * np.pi * r_ex**3)
        cases = {"herite 0.75V2": 0.75 * V**2, "latente 0.7s*2": 0.7 * sst**2,
                 "paroi s*2+0.75V2": sst**2 + 0.75 * V**2}
        print(f"\n### {name}: eps_b=({np.sqrt(eb)/1e3:.0f} km/s)^2, mean law density in r_ex "
              f"= {rho_core/(Msun/pc**3):.2e} Msun/pc3")
        print(" (A) escape at threshold: <eps_esc> in [eps_b, 1.86 eps_b] (1111 toy: 1.55-1.86)")
        for k, e in cases.items():
            lo, hi = e / (1.86 * eb), min(e / eb, 1.0)
            vinf = [v_rel(x * eb) / 1e3 for x in (0.0, 0.86)]
            print(f"   {k:18s} e/eps_b={e/eb:5.3f}  f_ev={lo:.3f}-{hi:.3f}  "
                  f"v_inf={vinf[0]:.0f}-{vinf[1]:.0f} km/s")
        print(" (B) thermalised hot escape (closed BE equilibrium then leak), non-rel formulas:")
        print("   m(eV) case               kT0/mc2   f_n0      f_ev      f_ev/f_n0  <v_inf>/c  e_res/e")
        for m_eV in (6e-3, 1e-2, 1.2e-2):
            m = mass(m_eV)
            for k, e in cases.items():
                kT0 = 10 ** kT_from_u(m, rho_core * e)
                fn0 = n_normal(m, kT0) * m / rho_core
                # integrate dU/<eps_esc>, eps_esc = (b^2+2b+2)/(b+1) kT, b = m eb / kT
                kTs = np.geomspace(kT0, m * eb / 30, 4000)
                U = np.array([u_normal(m, x) for x in kTs]) / rho_core  # per unit mass
                b = m * eb / kTs
                esc = (b**2 + 2 * b + 2) / (b + 1) * kTs / m
                dU = -np.diff(U)
                fev = np.sum(dU / (0.5 * (esc[1:] + esc[:-1])))
                # mean kinetic energy at infinity of escapees (energy-weighted by number)
                Ekin_inf = np.sum(dU / (0.5 * (esc[1:] + esc[:-1])) * (0.5 * (esc[1:] + esc[:-1]) - eb)) / fev
                eres = U[-1] / e
                print(f"   {m_eV:6.3g} {k:18s} {kT0/(m*c**2):8.2e} {fn0:9.2e} {fev:9.2e} {fev/fn0:8.2f}"
                      f"   {v_rel(Ekin_inf)/c:8.3f}   {eres:8.1e}")
        # closure check: what fraction of e is removed by f_ev*<eps>: by construction 1 - e_res/e
        print("   closure: e - f_ev<eps_esc> = e_res (thermal left at kT = m eps_b/30) -> see e_res/e;"
              " rotation (v_rot/V)^2/2 <= 0.012 V^2 (1111 T6) kept separately")


# ----------------------------------------------------------------------------- Q2
def q2():
    header("Q2  cascade: time for the energy front to climb from V to v_T (top step, f~1) "
           "vs age and leak time")
    print(" top-step time 1/(n sigma v_T) (no Bose gain, slowest step); lower steps have"
          " Bose gain f ~ kT/eps >> 1")
    for name, gp in GAL.items():
        V, r_ex = gp["V"], gp["r_ex"]
        rho_core = 3 * (V**2 * r_ex / G) / (4 * np.pi * r_ex**3)
        e = 0.75 * V**2
        print(f"\n### {name}")
        for m_eV in (2e-3, 4e-3, 6e-3, 1e-2, 1.2e-2):
            m = mass(m_eV)
            kT0 = 10 ** kT_from_u(m, rho_core * e)
            vT = vbar(m, kT0)
            nsteps = np.log2(kT0 / (m * V**2))
            row = []
            for r_kpc in (10, 50, 100, 200, r_ex / kpc):
                rho = rho_law(V, r_kpc * kpc)
                t_top = 1 / (rho * kop(m_eV) * vT) / Gyr
                fV = kT0 / (m * V**2)  # RJ occupation scale at eps ~ V^2 relative to top
                t_bottom = 1 / (rho * kop(m_eV) * V * fV) / Gyr
                row.append(f"r={r_kpc:5.0f}: top {t_top:8.1e} / bottom {t_bottom:8.1e}")
            r1 = kop(m_eV) * V**2 / (4 * np.pi * G)
            t_leak = 0.6 * r1 / vT / Gyr
            print(f" m={m_eV:6.3g}  v_T/c={vT/c:.3f}  ~{nsteps:4.1f} doublings  t_leak~{t_leak:8.2e} Gyr")
            for s in row:
                print("     " + s + " Gyr")


# ----------------------------------------------------------------------------- Q3
def q3():
    header("Q3  end of evaporative cooling (fixed depth eps_b) and residual agitation")
    for name, gp in GAL.items():
        V, r_ex = gp["V"], gp["r_ex"]
        eb = sst**2 + V**2
        print(f"\n### {name}")
        print("  m      r(kpc)  eta_f   kT_f/m^(1/2)(km/s)  f_n        sigma_eff(km/s)  sigma_eff/V   "
              "T/Tc     zero-point hbar/(m r)(m/s)  quantum depletion")
        for m_eV in (6e-3, 1e-2, 1.2e-2):
            m = mass(m_eV)
            r1 = kop(m_eV) * V**2 / (4 * np.pi * G)
            tau_core = r1 / r_ex
            for r_kpc in (10, 50, 100, r_ex / kpc):
                rho = rho_law(V, r_kpc * kpc)
                n = rho / m

                # freeze-out: n sigma vbar * eta e^-eta / tau_core * t_age = 0.77/eta
                def F(eta):
                    kT = m * eb / eta
                    G_ev = rho * kop(m_eV) * vbar(m, kT) * eta * np.exp(-eta) / max(tau_core, 1.0)
                    return np.log(G_ev * t_age * eta / 0.77)
                eta = brentq(F, 1.01, 200)
                kT = m * eb / eta
                fn = n_normal(m, kT) / n
                sig_eff = np.sqrt(fn * kT / m)  # 1D, P/rho with P ~ n_n kT (upper bound)
                kTc = 2 * np.pi * hbar**2 / m * (n / Z32) ** (2 / 3)
                a_s = np.sqrt(kop(m_eV) * m / (8 * np.pi))
                depl = 8 / (3 * np.sqrt(np.pi)) * np.sqrt(n * a_s**3)
                zp = hbar / (m * r_kpc * kpc)
                print(f"  {m_eV:6.3g} {r_kpc:6.0f}  {eta:6.2f}  {np.sqrt(kT/m)/1e3:10.1f}         "
                      f"{fn:9.2e}  {sig_eff/1e3:12.2e}   {sig_eff/V:9.2e}   {kT/kTc:8.1e}  {zp:10.2e}   {depl:8.1e}")
    print("\n  rotation (1111 T6, lambda_spin=0.035): (v_rot/V)^2 = 5e-4 (50 kpc), 2e-3 (100), 7e-3 (200),"
          " 0.024 (360)  -> v_rot/V = 0.02, 0.04, 0.09, 0.15")


# ----------------------------------------------------------------------------- Q4
def eddington_profile(m_eV, V, L_W, r_list, label):
    """Central (or enclosed) heat luminosity L carried out by diffusing hot quanta.
    u(r) = L r1 / (4 pi r^3 vbar), a_P = 2 kappa F / vbar, F = L/(4 pi r^2).
    Returns rows with kT, f_n, sigma_eff = sqrt(P_n/rho), a_P/g."""
    m = mass(m_eV)
    kap = kop(m_eV)
    r1 = kap * V**2 / (4 * np.pi * G)
    out = []
    for r in r_list:
        rho = rho_law(V, r)
        # self-consistent kT: u(kT) = L r1 /(4 pi r^3 vbar(kT))
        f = lambda lk: np.log(u_normal(m, 10**lk) * 4 * np.pi * r**3 * vbar(m, 10**lk) / (L_W * r1))
        kT = 10 ** brentq(f, -70, -5)
        vb = vbar(m, kT)
        fn = n_normal(m, kT) * m / rho
        P = (2 / 3) * u_normal(m, kT)
        sig = np.sqrt(P / rho)
        aP = 2 * kap * L_W / (4 * np.pi * r**2) / vb
        g = V**2 / r
        tau_r = r1 / r
        # mutual friction (normal-condensate drag) rate on coherent condensate motion
        gam = fn * rho * kap * vb
        out.append((r / kpc, np.sqrt(kT / m) / 1e3, vb / c, fn, sig / 1e3, sig / V, aP / g, tau_r,
                    gam * Gyr))
    return out


def q4():
    header("Q4  steady heating by baryons: heat leaks by diffusion of hot quanta; the heat flux "
           "pushes the condensate (a_P/g = 'Eddington ratio')")
    # --- heating sources (luminosity into the charge, Msun (km/s)^2/Gyr)
    # bar (MW): power = Omega_p * torque, torque = I_bar |dOmega/dt|
    Mbar, a_b, b_b = 1.5e10, 5.0, 1.5
    I_bar = Mbar * (a_b**2 + b_b**2) / 5  # Msun kpc^2
    Om = 40.0  # km/s/kpc
    L_bar_gkr = Om * I_bar * 18.0      # 1115: -15 to -22
    L_bar_obs = Om * I_bar * 4.5       # Chiba+2021 total (upper bound on charge share)
    # LMC-like sinking satellite: M_s V^2 ln(r_i/r_f) over ~2 Gyr
    Ms, V = 1.5e11, 175.0
    E_lmc = Ms * V**2 * np.log(50 / 10)
    L_lmc = E_lmc / 2.0
    # wall accretion (MW): dlnM/dt ~ 0.046/Gyr (Fakhouri+2010 mean at z=0, 1e12 Msun), e_acc = s*^2+0.75V^2
    Mc_MW = (175**2) * 360 / GKPC
    L_acc = 0.046 * Mc_MW * (248**2 + 0.75 * 175**2)
    # dwarf feedback: per cycle e ~ delta_b^2 (g_N/g) V^2/4, delta_b=0.3, gN/g=0.3, cycle 0.1-0.3 Gyr, r<2 kpc
    Vd = 50.0
    e_cyc = 0.3**2 * 0.3 * Vd**2 / 4
    Mc_d2 = Vd**2 * 2.0 / GKPC
    L_fb = (e_cyc / 0.1) * Mc_d2
    L_fb_lo = (e_cyc / 0.3) * Mc_d2
    # dwarf wall accretion
    Mc_d = Vd**2 * 100 / GKPC
    L_acc_d = 0.046 * Mc_d * (248**2 + 0.75 * Vd**2)
    print(f" sources (Msun (km/s)^2/Gyr, and W):")
    for k, L in (("bar MW, GKR 1115 (dOmega/dt=-18)", L_bar_gkr), ("bar MW, observed -4.5 (bound)", L_bar_obs),
                 ("LMC-like sinking (2 Gyr)", L_lmc), ("wall accretion MW (outer shell)", L_acc),
                 ("feedback dwarf (r<2 kpc), 0.1 Gyr cycle", L_fb), ("feedback dwarf, 0.3 Gyr cycle", L_fb_lo),
                 ("wall accretion dwarf (outer shell)", L_acc_d)):
        print(f"   {k:42s} L = {L:9.2e}  ({L*UNIT_L:8.2e} W)")
    # specific heating rates
    Mc10 = 175**2 * 10 / GKPC
    print(f"   specific: bar(GKR) over charge <10 kpc: H = {L_bar_gkr/Mc10:.0f} (km/s)^2/Gyr"
          f" = {L_bar_gkr/Mc10/175**2:.3f} V^2/Gyr; bar(obs) {L_bar_obs/Mc10:.0f}")
    print(f"   specific: LMC over charge <50 kpc: H = {L_lmc/(175**2*50/GKPC):.0f} (km/s)^2/Gyr;"
          f" total deposit/charge<50kpc = {E_lmc/(175**2*50/GKPC)/175**2:.2f} V^2")
    print(f"   specific: wall accretion MW H = {L_acc/Mc_MW:.0f} (km/s)^2/Gyr = {L_acc/Mc_MW/175**2:.3f} V^2/Gyr;"
          f" dwarf {L_acc_d/Mc_d:.0f} = {L_acc_d/Mc_d/Vd**2:.2f} V^2/Gyr")
    print(f"   specific: dwarf feedback H = {e_cyc/0.3:.1f}-{e_cyc/0.1:.1f} (km/s)^2/Gyr"
          f" = {e_cyc/0.3/Vd**2:.3f}-{e_cyc/0.1/Vd**2:.3f} V^2/Gyr")

    runs = [("bar GKR", 175e3, L_bar_gkr, [3, 5, 10, 20, 50, 100]),
            ("bar obs", 175e3, L_bar_obs, [3, 5, 10, 20, 50, 100]),
            ("LMC-like", 175e3, L_lmc, [10, 20, 50, 100]),
            ("feedback dwarf 0.1Gyr", 50e3, L_fb, [1, 2, 5, 10, 30]),
            ("feedback dwarf 0.3Gyr", 50e3, L_fb_lo, [1, 2, 5, 10, 30])]
    for m_eV in (4e-3, 6e-3, 1e-2, 1.2e-2):
        print(f"\n --- m = {m_eV:g} eV  (kappa = {kop(m_eV)*10:.2e} cm2/g)")
        print("   source            r(kpc)  sqrt(kT/m)km/s  vbar/c   f_n       sig_eff(km/s) sig_eff/V  "
              "a_P/g     tau(r)   drag(1/Gyr)")
        for lab, Vg, L, rl in runs:
            rows = eddington_profile(m_eV, Vg, L * UNIT_L, [x * kpc for x in rl], lab)
            for row in rows:
                r, sk, vb, fn, sg, sgV, ag, tr, gm = row
                flag = "  (tau<1: free escape, formula invalid)" if tr < 1 else ""
                print(f"   {lab:17s} {r:6.0f}  {sk:10.0f}      {vb:7.4f}  {fn:8.1e}  {sg:9.2e}    {sgV:8.1e}  "
                      f"{ag:8.2e}  {tr:8.1e}  {gm:8.1e}{flag}")
    # luminosity at which a_P/g = 0.03 (tau bound) at r, MW and dwarf
    header("Q4b  'Eddington' luminosity L_03 for a_P/g = 0.03 (equivalent tau), self-consistent vbar")
    for name, V, rl in (("MW", 175e3, [5, 10, 30, 100]), ("dwarf", 50e3, [1, 2, 5, 10])):
        for m_eV in (6e-3, 1e-2, 1.2e-2):
            s = []
            for rk in rl:
                r = rk * kpc
                f = lambda lL: np.log(eddington_profile(m_eV, V, 10**lL, [r], "")[0][6] / 0.03)
                lL = brentq(f, 20, 50)
                s.append(f"r={rk}: {10**lL/UNIT_L:8.2e}")
            print(f"  {name:5s} m={m_eV:6.3g}: L_03 (Msun (km/s)^2/Gyr): " + "  ".join(s))

    # coherent wakes: Landau critical velocity and shell-crossing time
    header("Q4c  Landau criterion and fate of coherent wakes (MW)")
    for m_eV in (6e-3, 1e-2):
        m = mass(m_eV)
        for r_kpc in (5, 10, 50):
            r = r_kpc * kpc
            rho = rho_law(175e3, r)
            kappa = 0.1 * kpc**2
            cs = np.sqrt(4 * np.pi * G * kappa * rho)
            Om_ = 175e3 / r
            # deep-MOND-ish oscillator frequency (1111): (w/Omega)^2 ~ 2 g_N/g, take g_N/g from MW model ~ min(1, ...)
            g = 175e3**2 / r
            gN_over_g = min(1.0, g / a0) if g > a0 else g / a0
            w0 = Om_ * np.sqrt(2 * gN_over_g)
            vL = np.sqrt(cs**2 + hbar * w0 / m)
            xi_c = hbar / (m * cs)
            n_sigma_w = rho * kop(m_eV) * 50e3  # stream-stream collision rate at w = 50 km/s
            print(f"  m={m_eV:g} r={r_kpc:3d} kpc: c_s={cs/1e3:6.2f} km/s, v_Landau={vL/1e3:6.2f} km/s "
                  f"(V/v_L={175e3/vL:5.0f}), healing {xi_c:7.1e} m, w0={w0*Gyr:5.2f}/Gyr, "
                  f"stream-stream rate (w=50 km/s) {n_sigma_w*Gyr:8.1e}/Gyr")
    print("  shell crossing of a phase-mixing coherent displacement xi: t_sc ~ r/(xi |dw0/dlnr|) ~"
          " (r/xi)/w0;  xi/r = 0.02 -> t_sc ~ 50/w0")


# ----------------------------------------------------------------------------- Q5
def q5():
    header("Q5  outside the window")
    for name, gp in GAL.items():
        V, r_ex = gp["V"], gp["r_ex"]
        eb = sst**2 + V**2
        rho_core = 3 * (V**2 * r_ex / G) / (4 * np.pi * r_ex**3)
        print(f"\n### {name}")
        print("  m(eV)   case            kT/m^(1/2)(km/s)  v/c     f_n       t_leak(Gyr)  "
              "sigma_cloud/V  P_n/(rho_c V^2)  (= tau-equivalent if it had an r^-2 gradient)")
        for m_eV in (1.5e-2, 3e-2, 0.1, 0.3):
            m = mass(m_eV)
            r1 = kop(m_eV) * V**2 / (4 * np.pi * G)
            for k, e in (("herite", 0.75 * V**2), ("paroi", sst**2 + 0.75 * V**2)):
                kT = 10 ** kT_from_u(m, rho_core * e)
                fn = n_normal(m, kT) * m / rho_core
                vb = vbar(m, kT)
                tl = 0.6 * r1 / vb / Gyr
                P = (2 / 3) * u_normal(m, kT)
                print(f"  {m_eV:6.3g}  {k:8s}  {np.sqrt(kT/m)/1e3:12.0f}      {vb/c:6.3f}  {fn:8.1e}  "
                      f"{tl:10.2e}   {np.sqrt(kT/m)/V:10.1f}    {2*P/(rho_core*V**2):8.2f}")
        print("  below the window (m < 6e-3): hot quanta optically thin -> escape at threshold (Q1-A);"
              " residual cold but f_ev = 0.14-1.")


if __name__ == "__main__":
    q1(); q2(); q3(); q4(); q5()
