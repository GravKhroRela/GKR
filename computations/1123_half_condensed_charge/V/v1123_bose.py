"""
1123 / V -- half-condensed charge (m ~ 0.3-1.8 eV): degeneracy, normal fraction, binding,
pressure balance, bar friction by a mixed charge.

Ideal Bose gas, NON-relativistic formulas (kT/mc^2 printed and checked), exact polylogs
g_{3/2}, g_{5/2} by quadrature (works above and below T_c). Interactions (contact cohesion of
1096) are neglected in the thermodynamics; they enter only through collision times.

MW charge density: law profile of 1119/V (out_q1_density.txt, McMillan 2017 baryons),
inner limit a0/(2 pi G r), SIS with V_inf = 177.8 km/s beyond 30 kpc, wall r_ex = 360 kpc.
Units: SI inside, printed in kpc, km/s, Msun/pc^3.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import zeta

G = 6.674e-11; c = 2.998e8; hbar = 1.0546e-34; eV = 1.602e-19; kB = 1.381e-23
Msun = 1.989e30; pc = 3.0857e16; kpc = 1e3 * pc; Gyr = 3.156e16
RHO_U = Msun / pc**3              # 1 Msun/pc^3 in kg/m^3
sst = 248e3                       # sigma_* (m/s)
Z32, Z52 = zeta(1.5), zeta(2.5)
GK = 4.30091e-6                   # kpc (km/s)^2/Msun
A0K = 1.132e-10 * kpc / 1e6       # a0 in (km/s)^2/kpc

# ------------------------------------------------------------------ MW law density (1119/V)
R_TAB = np.array([0.05, 0.1, 0.2, 0.5, 1.0, 1.1, 1.6, 2.0, 3.0, 4.0, 4.3, 5.0, 5.1, 6.0, 6.6,
                  8.0, 10.0, 11.0, 15.0, 20.0, 30.0])
RHO_TAB = np.array([2.5288, 1.2659, 0.6301, 0.2477, 0.1204, 0.1089, 0.0725, 0.0564, 0.0351,
                    0.0246, 0.0225, 0.0184, 0.0179, 0.0143, 0.0123, 0.0090, 0.0060, 0.0050,
                    0.0027, 0.0015, 0.0007])           # Msun/pc^3
VINF = 177.8
R_EX = 360.0
VC_TAB = {0.1: 64, 1.0: 162, 3.0: 205, 6.6: 225, 11.0: 222, 30.0: 198, 100.0: 183, 300.0: 178}


def rho_sis(r_kpc, V=VINF):
    return V**2 / (4 * np.pi * GK * r_kpc**2) / 1e9     # Msun/pc^3


def rho_law(r_kpc):
    r = np.atleast_1d(np.asarray(r_kpc, float))
    out = np.empty_like(r)
    lo = r < R_TAB[0]
    hi = r > 30.0
    mid = ~(lo | hi)
    out[lo] = A0K / (2 * np.pi * GK * r[lo]) / 1e9
    out[mid] = np.exp(np.interp(np.log(r[mid]), np.log(R_TAB), np.log(RHO_TAB)))
    # SIS beyond 30 kpc, matched continuously at 30 kpc
    out[hi] = rho_sis(r[hi]) * (RHO_TAB[-1] / rho_sis(30.0))
    return out if out.size > 1 else out[0]


def M_law(r_kpc):
    rr = np.geomspace(1e-3, r_kpc, 4000)
    return np.trapezoid(4 * np.pi * rr**2 * rho_law(rr) * 1e9, rr)   # Msun


# ------------------------------------------------------------------ ideal Bose gas
def g_s(s, z):
    """polylog Li_s(z) for 0 < z <= 1 by quadrature (Bose integral)."""
    if z >= 1.0:
        return zeta(s)
    from math import gamma
    f = lambda x: x**(s - 1) / (np.exp(x) / z - 1.0)
    v1, _ = quad(f, 0, 1, limit=200)
    v2, _ = quad(f, 1, np.inf, limit=200)
    return (v1 + v2) / gamma(s)


def mass(m_eV):
    return m_eV * eV / c**2


def nlam3(rho_SI, m_eV, s2):
    """degeneracy n lambda_T^3 with kT/m = s2 (m^2/s^2)."""
    m = mass(m_eV)
    return rho_SI * (2 * np.pi)**1.5 * hbar**3 / (m**4 * s2**1.5)


def s2_c(rho_SI, m_eV):
    """kT_c/m for density rho."""
    m = mass(m_eV)
    n = rho_SI / m
    return 2 * np.pi * hbar**2 / m**2 * (n / Z32)**(2 / 3)


def rho_sat(m_eV, s2):
    """saturated (z=1) normal density at kT/m = s2 (kg/m^3)."""
    m = mass(m_eV)
    return m * Z32 * (m * m * s2 / (2 * np.pi * hbar**2))**1.5


def state_from_e(rho_SI, m_eV, e):
    """Uniform ideal Bose gas of mass density rho and kinetic energy e per unit mass.
    Returns s2 = kT/m, f_n (normal fraction), D = n lam^3, z."""
    # degenerate branch: e = 1.5 (Z52/Z32) s2 f_n, f_n = rho_sat(s2)/rho
    def edeg(s2):
        return 1.5 * (Z52 / Z32) * s2 * min(rho_sat(m_eV, s2) / rho_SI, 1.0)
    s2c = s2_c(rho_SI, m_eV)
    e_c = 1.5 * (Z52 / Z32) * s2c
    if e <= e_c:
        s2 = brentq(lambda x: edeg(x) - e, 1e-12 * s2c, s2c, xtol=1e-30, rtol=1e-12)
        return s2, rho_sat(m_eV, s2) / rho_SI, nlam3(rho_SI, m_eV, s2), 1.0
    # non-degenerate (z<1): n lam^3 = g32(z), e = 1.5 s2 g52/g32
    def fz(lz):
        z = np.exp(lz)
        s2 = e / (1.5 * g_s(2.5, z) / g_s(1.5, z))
        return nlam3(rho_SI, m_eV, s2) - g_s(1.5, z)
    lz = brentq(fz, -60, -1e-12)
    z = np.exp(lz)
    s2 = e / (1.5 * g_s(2.5, z) / g_s(1.5, z))
    return s2, 1.0, nlam3(rho_SI, m_eV, s2), z


MASSES = [0.3, 1.0, 1.46, 1.8, 1e-2]
E_LIST = [0.1, 0.3, 1.0]
RADII = [0.1, 0.5, 1.0, 3.0, 6.6, 11.0, 30.0, 100.0, 200.0, 360.0]


def header(s):
    print("\n" + "=" * 110 + "\n" + s + "\n" + "=" * 110)


def q0_checks():
    header("Q0  checks: law profile, inventory, sigma_c on the domain mean, 1078 scaling")
    for r in RADII:
        print(f"  r={r:6.1f} kpc  rho_law={rho_law(r):.3e} Msun/pc3")
    Mt = M_law(R_EX)
    rho_mean = Mt / (4 / 3 * np.pi * R_EX**3) / 1e9
    print(f"  M_law(<{R_EX:.0f} kpc) = {Mt:.3e} Msun ; mean density {rho_mean:.3e} Msun/pc3")
    for m in [0.3, 1.0, 1.46, 1.8]:
        sc = np.sqrt(s2_c(rho_mean * RHO_U, m)) / 1e3
        print(f"  m={m:5.2f} eV: sigma_c(1D, kT_c/m) at the domain mean = {sc:7.1f} km/s"
              f"  [protocol 1075: 344 (m/eV)^-4/3 = {344*m**(-4/3):6.1f}]")
    # density at which sigma_c = 344 km/s at 1 eV
    rr = brentq(lambda lr: np.sqrt(s2_c(10**lr * RHO_U, 1.0)) - 344e3, -12, 0)
    print(f"  sigma_c(1 eV) = 344 km/s requires rho = {10**rr:.2e} Msun/pc3")
    print("  scaling at fixed e (domain mean): f_n = [rho_sat(e/(0.77 f_n))/rho] -> f_n ∝ m^(8/5) e^(3/5) rho^(-2/5)")


def q1_local():
    header("Q1  LOCAL degeneracy (each shell keeps its own e, no exchange): D(r), kT_c/m, f_n, sqrt(kT/m)")
    print("  D_V = n lam^3 at kT/m = V_c^2 (reference agitation);  e in units of sigma*^2;  "
          "'sig_n' = sqrt(kT/m) of the normal part")
    for m in MASSES:
        print(f"\n### m = {m:g} eV")
        print("   r(kpc) rho(Msun/pc3)  D_V       sqrt(kTc/m)  | " +
              " | ".join([f"e={e:3.1f}: f_n    sig_n(km/s) kT/mc2 " for e in E_LIST]))
        for r in RADII:
            rho = rho_law(r) * RHO_U
            Vc = np.interp(np.log(r), np.log(list(VC_TAB.keys())), list(VC_TAB.values()))
            D_V = nlam3(rho, m, (Vc * 1e3)**2)
            sc = np.sqrt(s2_c(rho, m)) / 1e3
            row = []
            for e in E_LIST:
                s2, fn, D, z = state_from_e(rho, m, e * sst**2)
                row.append(f"   {fn:9.2e} {np.sqrt(s2)/1e3:9.1f} {s2/c**2:8.1e}")
            print(f"   {r:6.1f} {rho/RHO_U:10.3e} {D_V:9.2e} {sc:10.1f}  |" + " |".join(row))


def q1_global():
    header("Q1b  GLOBAL equilibrium (uniform T: H-theorem of 1111 + two-fluid hydrostatics) in the MW domain")
    print("  Normal part uniform at rho_n = rho_sat(T) inside the law zone (force-free, P = P_sat(T)).")
    print("  Total energy E = e * M_law(<360). Wall radius kept at 360 kpc (mass of the normal part taken")
    print("  from the inventory). Law zone ends at r_L where rho_law(r_L) = rho_n.")
    Mt = M_law(R_EX)
    Vol = 4 / 3 * np.pi * (R_EX * kpc)**3
    out = {}
    for m in MASSES:
        print(f"\n### m = {m:g} eV")
        print("    e/s*^2  sqrt(kT/m)  kT/mc2   rho_n(Msun/pc3)  <f_n>   r_L(kpc)  f_n(1.1) f_n(6.6) f_n(11)"
              "  P_n [Msun(km/s)^2/kpc^3]  wall_ratio")
        for e in E_LIST:
            Etot = e * sst**2 * Mt * Msun          # J
            # E = 1.5 * P_sat * Vol for uniform normal gas, P_sat = (Z52/Z32) rho_sat s2
            fE = lambda ls2: np.log(1.5 * (Z52 / Z32) * rho_sat(m, 10**ls2) * 10**ls2 * Vol / Etot)
            try:
                ls2 = brentq(fE, 0, 20)
            except ValueError:
                print(f"    {e:4.1f}  (no solution)")
                continue
            s2 = 10**ls2
            rn = rho_sat(m, s2) / RHO_U
            fbar = rn * 1e9 * Vol / kpc**3 / Mt
            rL = brentq(lambda r: rho_law(r) - rn, 1e-3, 1e4) if rn > rho_law(1e4) else np.inf
            P = (Z52 / Z32) * rn * 1e9 * s2 / 1e6
            fl = [min(rn / rho_law(r), 9.99) for r in (1.1, 6.6, 11.0)]
            print(f"    {e:4.1f}  {np.sqrt(s2)/1e3:9.1f}  {s2/c**2:8.1e}  {rn:12.3e}  {fbar:7.3f}  {rL:8.1f}"
                  f"  {fl[0]:7.2e} {fl[1]:7.2e} {fl[2]:7.2e}   {P:10.3e}   {P/2.59e7:7.2f}")
            out[(m, e)] = (s2, rn, rL)
    print("\n  wall_ratio = P_n / 2.59e7 (max wall resistance of 1122/V). <f_n> = normal mass / M_law(<360).")
    print("  If <f_n> > 1 the energy cannot be stored at that T inside the volume: the charge is fully normal")
    return out


def q1_ratio_law():
    header("Q1c  Maximum uniform normal density compatible with the law out to R_law, and f_n at the bar")
    for RL in (30.0, 50.0, 150.0, 280.0):
        rn = rho_law(RL)
        print(f"  law to {RL:5.0f} kpc: rho_n <= {rn:.2e} Msun/pc3 -> f_n(1.1 kpc) <= {rn/rho_law(1.1):.1e}, "
              f"f_n(6.6) <= {rn/rho_law(6.6):.1e}, f_n(11) <= {rn/rho_law(11.):.1e}")
        for m in [0.3, 1.0, 1.46, 1.8]:
            s2 = brentq(lambda x: rho_sat(m, x) / RHO_U - rn, 1e-6, 1e16)
            print(f"      m={m:5.2f} eV: then sqrt(kT/m) = {np.sqrt(s2)/1e3:8.2f} km/s (sigma/V(6.6) = "
                  f"{np.sqrt(s2)/1e3/225:.3f})")


def q2_inner_zone():
    header("Q2b  Can a non-degenerate warm CENTRE coexist with a degenerate law zone outside? (pressure match)")
    print("  P_in(r_n) = P_out = P_sat(T_out);  normal-phase P <= P_sat(T) at any z  =>  T_out <= T_in.")
    print("  Law outside needs rho_sat(T_out) <= rho_law(R_law).  => rho_in(r_n) = P_out/(phi s_in^2),")
    print("  phi = g52/g32 in [0.513,1]  =>  rho_in(r_n) <= rho_law(R_law) (s_out/s_in)^2 <= rho_law(R_law).")
    print("  Inside r_n the warm gas is held at most by g_b (full support): rho_in(r) <= rho_in(r_n) exp[(Phi_b(r_n)-Phi_b(r))/s^2]")
    print("  Upper bound: r_n -> infinity, |Phi_b(6.6)| from the spherical McMillan baryons.")
    # spherical monopole baryon potential: Phi(r) = -G M(<r)/r - G int_r^inf 4 pi rho r' dr'
    # use enclosed spherical masses of 1119/V (monopole) and an exponential tail
    rM = np.array([0.48, 1.05, 2.05, 4.05, 6.55, 10.05, 20.05, 50.0, 100.0])
    MM = np.array([1.916e9, 6.563e9, 1.544e10, 3.007e10, 4.341e10, 5.399e10, 6.314e10, 6.6e10, 6.645e10])
    rr = np.geomspace(0.48, 2000, 4000)
    Mi = np.interp(np.log(rr), np.log(rM), MM)
    g = GK * Mi / rr**2
    # Phi(r) relative to infinity
    Phi = -np.array([np.trapezoid(g[i:], rr[i:]) for i in range(len(rr))]) - GK * 6.645e10 / rr[-1]
    P66 = np.interp(6.6, rr, Phi)
    P1 = np.interp(1.1, rr, Phi)
    print(f"  Phi_b(6.6 kpc) = {P66:.3e} (km/s)^2 ;  Phi_b(1.1) = {P1:.3e}")
    for RL in (50.0, 150.0):
        print(f"\n  law outside to R_law = {RL:.0f} kpc (rho_law = {rho_law(RL):.2e} Msun/pc3):")
        for sig in (60, 84, 100, 120, 155):
            gain = np.exp(-P66 / sig**2)
            rmax = rho_law(RL) * gain
            print(f"    s_in = {sig:4d} km/s (s/V(6.6) = {sig/225:.2f}): rho_in(6.6) <= {rmax:.2e} Msun/pc3 "
                  f"= {rmax/rho_law(6.6):.2e} x rho_law(6.6) [data need 0.007-0.012]")
        need = brentq(lambda s: rho_law(RL) * np.exp(-P66 / s**2) - 0.007, 10, 1000)
        print(f"    -> rho_in(6.6) >= 0.007 needs s_in <= {need:.1f} km/s (s/V = {need/225:.2f})")
        for m in [0.3, 1.0, 1.46, 1.8]:
            D = nlam3(0.010 * RHO_U, m, (need * 1e3)**2)
            print(f"       m={m:5.2f}: D = n lam^3 at rho=0.010, s={need:.0f}: {D:.2f} "
                  f"({'non-degenerate' if D < Z32 else 'DEGENERATE'})")
    print("\n  Equal temperatures (T_in = T_out) are excluded anyway: mu + m Phi = const, deeper Phi => z > 1")
    print("  inside => the centre condenses first (BEC in a trap). The centre is the MOST degenerate point.")


def q2_times():
    header("Q2c  collisions, sound crossing, evaporation over the step (MW), heat transport")
    kop = lambda m: 1.48e15 * m**5 * 0.1   # m^2/kg, 1096 contact, extrapolated
    for m in [0.3, 1.0, 1.46, 1.8]:
        print(f"\n### m = {m} eV   sigma/m = {kop(m)*10:.2e} cm^2/g (1096 law extrapolated, no Bose gain)")
        for r in (1.1, 6.6, 50.0, 300.0):
            rho = rho_law(r) * RHO_U
            vb = 200e3
            mfp = 1 / (rho * kop(m))
            print(f"   r={r:6.1f}: mean free path = {mfp/kpc:.2e} kpc ; t_coll = {mfp/vb:.2e} s")
    print("\n  sound/second-sound crossing of 10 kpc at ~150 km/s: "
          f"{10*kpc/150e3/Gyr:.3f} Gyr ;  of 360 kpc: {360*kpc/150e3/Gyr:.2f} Gyr")
    print("\n  Surface evaporation over the step eps_b = s*^2 + V^2 (Maxwell tail, collisional skin):")
    print("  t_ev = (4/3) R rho_mean / (rho_n vbar (1+x) e^-x),  x = eps_b/(kT/m)")
    Mt = M_law(R_EX); rho_mean = Mt / (4 / 3 * np.pi * R_EX**3)
    for s in (100, 130, 160, 200, 250):
        x = (sst**2 + 178e3**2) / (s * 1e3)**2
        vb = np.sqrt(8 / np.pi) * s * 1e3
        for frac in (0.3, 1.0):
            t = 4 / 3 * R_EX * kpc / (frac * vb * (1 + x) * np.exp(-x)) / Gyr
            print(f"    sqrt(kT/m)={s:3d} km/s  x={x:5.2f}  rho_n/rho_mean={frac:3.1f}  t_ev = {t:9.2e} Gyr")
    print("\n  Bar heat flux (1117: L_obs = 1.47e13 Msun(km/s)^2/Gyr) at r = 5 kpc:")
    L = 1.47e13 / 1.0227                      # Msun (km/s)^3 / kpc
    q = L / (4 * np.pi * 25)                  # Msun (km/s)^3/kpc^3
    for m in [1.0, 1.8]:
        for frac_label, rn in (("f_n from law to 150 kpc", rho_law(150.)), ("f_n ~ 1 (warm centre)", 0.018)):
            s2 = brentq(lambda x: rho_sat(m, x) / RHO_U - rn, 1e-6, 1e16) / 1e6
            s2 = max(s2, 1.0)
            P = (Z52 / Z32) * rn * 1e9 * s2
            vn = q / (2.5 * P)
            print(f"    m={m}: {frac_label:24s} rho_n={rn:.1e}, sqrt(kT/m)={np.sqrt(s2):7.1f} km/s,"
                  f" counterflow v_n = q/(5/2 P_n) = {vn:.2e} km/s")
        # 1117 opacity formula a_P/g = 2 kappa L/(4 pi r vbar V^2)
        kap = 1.48e15 * m**5 * 0.1
        Lw = 1.47e13 * Msun * 1e6 / Gyr
        aP = 2 * kap * Lw / (4 * np.pi * 5 * kpc * 2e5 * (220e3)**2)
        print(f"    m={m}: 1117 opacity-push formula extrapolated: a_P/g = {aP:.1e} (diffusive Eddington limit)")


def q3_bar():
    header("Q3  bar: mixed charge  Omega_dot = Omega_ref [F_c (1 - f_n) + F_n f_n],  Omega_ref = -2.4 +- 0.3")
    print("  F_c = 8 (cold condensate, 1115 corrected by 1119), F_n = 1 if the normal part is a warm")
    print("  collisionless halo of sigma/V >~ 0.5 (1119 test particles). Linear superposition (Ca).")
    for Fc in (8.0, 5.0):
        for ref in (-2.1, -2.4, -2.7):
            fmin = (Fc - 7.3 / abs(ref)) / (Fc - 1)
            print(f"   F_c={Fc}: ref={ref}: inside 2 sigma (>= -7.3) needs f_n >= {fmin:.2f}; "
                  f"at 1 sigma (>= -5.9) needs f_n >= {(Fc - 5.9/abs(ref))/(Fc-1):.2f}")
    print("\n  Omega_dot for representative f_n at the resonances (1-11 kpc):")
    for fn in (1e-3, 1e-2, 0.1, 0.3, 0.5, 0.7, 0.9, 1.0):
        print(f"    f_n={fn:6.3f}: Omega_dot = {-2.4*(8*(1-fn)+fn):6.1f}  (F_c=5: {-2.4*(5*(1-fn)+fn):6.1f})")


def q4_dwarf():
    header("Q4  dwarf (V=50, r_ex=100 kpc) and group (V=400 / 600 km/s) : local degeneracy at kT/m = V^2 and"
           " at e = sigma*^2 (heat of the wall, 1122)")
    for name, V, rex in (("dwarf", 50.0, 100.0), ("group", 400.0, 600.0), ("group", 600.0, 1000.0)):
        Mt = V**2 * rex / GK
        rmean = Mt / (4 / 3 * np.pi * rex**3) / 1e9
        print(f"\n### {name} V={V}: mean density {rmean:.2e} Msun/pc3")
        for m in [0.1, 0.3, 1.0, 1.8]:
            row = []
            for r in (1.0, 10.0, rex):
                rho = rho_sis(r, V) * RHO_U
                D = nlam3(rho, m, (V * 1e3)**2)
                s2, fn, _, _ = state_from_e(rho, m, sst**2)
                row.append(f"r={r:5.0f}: D_V={D:8.2e} f_n(e=s*^2)={fn:7.1e}")
            sc = np.sqrt(s2_c(rmean * RHO_U, m)) / 1e3
            print(f"   m={m:4.1f}: sigma_c(mean)={sc:7.1f} km/s | " + " | ".join(row))


if __name__ == "__main__":
    q0_checks()
    q1_local()
    q1_global()
    q1_ratio_law()
    q2_inner_zone()
    q2_times()
    q3_bar()
    q4_dwarf()
