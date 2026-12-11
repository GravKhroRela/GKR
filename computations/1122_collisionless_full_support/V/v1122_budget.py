"""1122 V -- energy budgets (Q1, Q2, Q5, Q5bis), analytic orders of magnitude.
Units: kpc, km/s, Msun. G = 4.30091e-6 kpc (km/s)^2/Msun. tau = 2 sigma^2 / V^2, e = 1.5 sigma^2 (3D)."""
import numpy as np

G = 4.30091e-6
A0 = 1.132e-10 * 3.0857e19 / 1e6        # (km/s)^2/kpc
SS = 248.0 ** 2                         # sigma_*^2
MSUN, KMS2 = 1.989e30, 1e6
GYR_S = 3.156e16
out = []
P = lambda *a: out.append(" ".join(str(x) for x in a))

def tau_of_e(e, V):
    return 4.0 * e / (3.0 * V ** 2)

P("=== Q1: specific energies (km/s)^2 and tau-equivalent if thermalised in the mass that carries them ===")
for name, V in [("MW V=200", 200.), ("MW V=230", 230.), ("dwarf V=50", 50.)]:
    Mb = V ** 4 / (G * A0)
    P(f"\n{name}: M_b(law) = {Mb:.2e} Msun; tau<0.03 <=> sigma<{0.1225*V:.1f} km/s, e<{0.0225*V**2:.0f}")
    for Vp in (23., 27.):
        e = 0.75 * Vp ** 2
        P(f"  (a) inherited at V_pol={Vp:.0f}: e={e:.0f}  tau={tau_of_e(e,V):.3f}")
    for f in (0.5, 1.0):
        e = 0.5 * (f * V) ** 2
        P(f"  (b) infall only, entry speed {f:.1f} V: e={e:.0f}  tau={tau_of_e(e,V):.2f}")
    e = SS
    P(f"  (c) latent step sigma*^2: e={e:.0f}  tau={tau_of_e(e,V):.1f}")
    e = SS + 0.5 * V ** 2
    P(f"  (b)+(c) static slow wall, entry at V: e={e:.0f}  tau={tau_of_e(e,V):.1f}  sigma_1D={np.sqrt(2*e/3):.0f}")
    # virial: hot charge held only by baryons: 2K <= M <G M_b / r> -> r_conf ~ G M_b /(3 sigma^2)=G M_b/(2e)
    P(f"  virial confinement radius (hot charge, baryons only) r < G M_b/(2e) = {G*Mb/(2*e):.2f} kpc")

P("\n=== Moving wall: kinetic gain of a particle crossing an expanding wall (Galilean, wall frame static) ===")
P("dK/sigma*^2 = 1 - v_w (u1-u0)/sigma*^2, u0 = v+v_w, u1 = sqrt(u0^2+2 sigma*^2); exit after crossing if u0^2 > 4 v_w (u1-v_w)")
for v in (50., 100., 200.):
    for vw in (0., 25., 50., 100., 300., 1000., 3000.):
        u0 = v + vw; u1 = np.sqrt(u0 ** 2 + 2 * SS)
        dK = SS - vw * (u1 - u0)
        trapped = not (u0 ** 2 > 4 * vw * (u1 - vw))
        P(f"  v={v:5.0f} v_w={vw:6.0f}: dK/s*^2={dK/SS:6.3f}  speed inside={u1-vw:6.0f}  trapped={trapped}")
# mean wall speed today
for Rw in (500., 750.):
    P(f"  mean wall speed R_w/t (R_w={Rw:.0f} kpc, t=13.8 Gyr): {Rw/(13.8*1.0227):.0f} km/s;  R_w*H0 = {Rw*0.0674:.0f} km/s")

P("\n=== Inventory: law needs M_c(<r) ~ V_f^2 r / G ===")
Vf = 177.0
for f in (0.02, 0.04, 0.25, 1.0):
    P(f"  usable cold fraction f={f:.2f} of inventory to r_ex=360 kpc -> law holds to ~{f*360:.0f} kpc")
Mc_ex = Vf ** 2 * 360 / G
P(f"  MW inventory M_c(<360) = {Mc_ex:.2e} Msun (M_c/M_b = {Mc_ex/6.6e10:.0f})")

P("\n=== Q4 aux: bar energy budget vs heat needed at corotation ===")
Mbar, Rbar, Om = 1.5e10, 5.0, 40.0
I = Mbar * Rbar ** 2 / 3.0
Ebar = 0.5 * I * Om ** 2
for Omdot in (2.0, 4.0):
    P(f"  bar: I={I:.2e} Msun kpc^2, KE={Ebar:.2e}; energy fed by slowdown over 8 Gyr at Om_dot=-{Omdot}: {I*Om*Omdot*8:.2e} Msun (km/s)^2")
for r in (8.0, 12.0):
    Mc_r = (225 ** 2 - 180 ** 2) * r / G
    need = 1.5 * 155 ** 2 * Mc_r
    P(f"  heat to bring charge inside {r:.0f} kpc (M_c={Mc_r:.2e}) to sigma=155: {need:.2e};  sigma=0.3V=68: {1.5*68**2*Mc_r:.2e}")
Ed = 0.5 * 4.6e10 * 220 ** 2
P(f"  disc rotational KE ~ {Ed:.2e}")

P("\n=== Q5: u-field radiation bound (MW) ===")
Ku = 4e29                      # J/m
kpc = 3.0857e19
for Rw in (500., 750.):
    Eu = 6 * np.pi * Ku * Rw * kpc    # (Ku/2) int (grad u)^2 over layer of thickness ~R/3
    V, tH = 200e3, 13.8 * GYR_S
    Prad_tH = Eu * (V / 3e8) * (V * tH / (Rw * kpc))
    Eheat = Mc_ex * MSUN * 0.75 * SS * KMS2
    P(f"  R_w={Rw:.0f}: E_u ~ {Eu:.1e} J ; monopole-radiation bound over t_H ~ {Prad_tH:.1e} J ; heat to remove ~ {Eheat:.1e} J ; ratio {Prad_tH/Eheat:.1e}")

P("\n=== Q5: wall pdV work (hot uniform charge pushing the wall) ===")
rho_bar = 0.265 * 126.0       # mean charge density today Msun/kpc^3
w = 12.6 * rho_bar * SS       # upper bound of wall resistance per volume ~ Pi(1)
Rw = 600.
Vol0 = 4 / 3 * np.pi * Rw ** 3
e = 0.75 * SS + 0.5 * 0.7 * Vf ** 2
P0 = 2 / 3 * e * 0.75 * Mc_ex / Vol0
Veq = Vol0 * (P0 / w) ** 0.6
P(f"  P0={P0:.2e}, w<={w:.2e} Msun(km/s)^2/kpc^3 ; equilibrium R={ (3*Veq/4/np.pi)**(1/3):.0f} kpc ; sigma^2 factor {(Vol0/Veq)**(2/3):.2f} ; tau after = {tau_of_e(e*(Vol0/Veq)**(2/3), Vf):.2f}")

P("\n=== Q5bis: baryons as sink ===")
cases = [("MW", 6.6e10, Mc_ex, 220., 550.), ("MW cosmic ratio", 6.6e10, 6.6e10 * 5.4, 220., 550.),
         ("dwarf V=50", 50 ** 4 / (G * A0), 50 * 50 ** 4 / (G * A0), 50., 150.)]
for name, Mb, Mc, V, vesc in cases:
    eper = SS + 0.7 * V ** 2
    Etot = Mc * eper
    eb = Etot / Mb
    P(f"  {name}: M_c/M_b={Mc/Mb:.0f}; energy per unit baryon mass {eb:.2e} (km/s)^2 -> v={np.sqrt(2*eb):.0f} km/s ; vs v_esc^2/2={0.5*vesc**2:.0f}: x{eb/(0.5*vesc**2):.0f}")
    Ej = Etot * MSUN * KMS2
    for tdep in (1.0, 10.0):
        P(f"     E={Ej*1e7:.1e} erg ; mean luminosity over {tdep:.0f} Gyr = {Ej*1e7/(tdep*GYR_S):.1e} erg/s")
# disc survival: fraction of energy into stellar disc that would raise sigma_z from 20 to 40 km/s
Md = 4.6e10
dE = 1.5 * (40 ** 2 - 20 ** 2) * Md
P(f"  MW disc: raising sigma from 20 to 40 km/s costs {dE:.2e}; fraction of the charge heat {dE/(Mc_ex*(SS+0.7*220**2)):.1e}")
# equipartition direction
for mc2 in (6e-3, 1.2e-2):
    m_kg = mc2 * 1.783e-36
    P(f"  equipartition: m={mc2} eV, quanta 'temperature' m sigma^2 at 250 km/s = {m_kg*(250e3)**2/1.381e-23:.1e} K-equivalent per quantum; stars m*sigma^2 ~ {MSUN*(30e3)**2/1.381e-23:.1e} K")

open("out_budget.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
