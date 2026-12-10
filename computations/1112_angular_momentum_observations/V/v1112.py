"""1112 / V : short numerical checks for the analytic answers A1-A5.
Units: kpc, km/s, Msun.  G = 4.30e-6 kpc (km/s)^2 / Msun ; a0 = 3703 (km/s)^2/kpc.
Law approximated by the 'simple' nu function (article: within 3.5 %).
"""
import numpy as np
from scipy.special import i0, i1, k0, k1
from scipy.integrate import quad

G = 4.30e-6
A0 = 3703.0
CHI = 0.428            # Chandrasekhar velocity factor for X = 1 (isothermal, circular)
KPC_KMS_GYR = 0.978    # 1 kpc/(km/s) = 0.978 Gyr

def nu(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / y)

def disk_gN(R, Md, Rd):
    y = R / (2 * Rd)
    S0 = Md / (2 * np.pi * Rd**2)
    V2 = 4 * np.pi * G * S0 * Rd * y**2 * (i0(y) * k0(y) - i1(y) * k1(y))
    return V2 / R

def hern_gN(R, Mb, a):
    return G * Mb / (R + a)**2

def model(name, Md, Rd, hz, Mb, ab):
    R = np.linspace(0.3, 30, 3000)
    gN = disk_gN(R, Md, Rd) + hern_gN(R, Mb, ab)
    n = nu(gN / A0)
    g = n * gN
    Sb = Md / (2 * np.pi * Rd**2) * np.exp(-R / Rd)          # Msun/kpc^2
    cap = A0 / (2 * np.pi * G)                                # area-law cap on the phantom sheet
    Sph = np.minimum((n - 1) * Sb, cap)
    Mph_tot = R**2 * (g - gN) / G                              # spherical estimate of phantom mass
    Mph_disk = np.concatenate([[0], np.cumsum(0.5 * (Sph[1:] * R[1:] + Sph[:-1] * R[:-1]) * np.diff(R))]) * 2 * np.pi
    Msph = np.maximum(Mph_tot - Mph_disk, 0)
    rho_sph = np.gradient(Msph, R) / (4 * np.pi * R**2)
    rho_sph_all = np.gradient(Mph_tot, R) / (4 * np.pi * R**2)  # all phantom mass spread spherically (Lambda-CDM like)
    out = dict(R=R, gN=gN, g=g, nu=n, Sb=Sb, Sph=Sph, rho_sph=rho_sph, rho_all=rho_sph_all,
               Mph_tot=Mph_tot, Mph_disk=Mph_disk, hz=hz, Md=Md, Rd=Rd, Mb=Mb)
    print(f"\n=== {name}: Md={Md:.1e} Rd={Rd} hz={hz} Mb={Mb:.1e}  cap(area law)={cap/1e6:.0f} Msun/pc^2")
    print(" R    V_c   nu    Sigma_b  Sigma_ph  rho_disk_ph  rho_sph   rho_all   ratio_disk/sph  f_ph(<R)  Mph_disk/Mph_tot")
    for Rx in [2, 3, 4, 5, 6, 8, 10, 15, 20]:
        i = np.argmin(abs(R - Rx))
        rd = Sph[i] / (2 * hz)
        fph = Mph_tot[i] / (Mph_tot[i] + R[i]**2 * gN[i] / G)
        print(f"{Rx:4.0f} {np.sqrt(g[i]*R[i]):6.0f} {n[i]:5.2f} {Sb[i]/1e6:8.0f} {Sph[i]/1e6:8.1f} "
              f"{rd/1e9:10.4f} {rho_sph[i]/1e9:9.4f} {rho_sph_all[i]/1e9:9.4f} {rd/max(rho_sph[i],1):10.2f} "
              f"{fph:8.2f} {Mph_disk[i]/Mph_tot[i]:8.2f}")
    return out

def slab_log(h, b):
    """effective Coulomb log of a slab of half-thickness h, perturber in mid-plane (impulse approx.)"""
    if b < h:
        return np.log(h / b) + 2 / np.pi
    return (2 / np.pi) * h / b

def clump_channels(m, Rx, b_min, mu, Q=0.67, lnL_sph=None):
    """migration rates (per t_d) : disk (DSC09 eq. 19), sphere of charge/halo, phantom sheet."""
    R = m['R']; i = np.argmin(abs(R - Rx))
    V = np.sqrt(m['g'][i] * Rx)
    Mtot = Rx * V**2 / G
    Mdisk_in = m['Md'] * (1 - (1 + Rx / m['Rd']) * np.exp(-Rx / m['Rd'])) + m['Mb'] * Rx**2 / (Rx + 0.5)**2
    delta = min(m['Md'] * (1 - (1 + Rx / m['Rd']) * np.exp(-Rx / m['Rd'])) / Mtot, 1)
    t_mig_disk = 2.1 * Q**2 / delta**2                      # in t_d (DSC09 eq. 19)
    Mcl = mu * m['Md']
    td = Rx / V
    if lnL_sph is None:
        lnL_sph = np.log(Rx / b_min)
    # Chandrasekhar decay time of the orbit, t = M V / F, F = 4 pi G^2 M^2 rho lnL / V^2 (cold medium)
    def t_df(rho, L):
        F_over_M = 4 * np.pi * G**2 * Mcl * rho * L / V**2
        return V / F_over_M / td
    t_sph_cold = t_df(m['rho_sph'][i], lnL_sph)
    t_all_LCDM = t_df(m['rho_all'][i], lnL_sph) / CHI
    rho_d = m['Sph'][i] / (2 * m['hz'])
    t_slab = t_df(rho_d, slab_log(m['hz'], b_min))
    r_disk = 1 / t_mig_disk
    r_L = r_disk + 1 / t_all_LCDM
    r_G = r_disk + 1 / t_sph_cold + 1 / t_slab
    return dict(delta=delta, t_mig_disk=t_mig_disk, t_sph=t_sph_cold, t_slab=t_slab, t_L=t_all_LCDM,
                alpha_L=(1 / t_all_LCDM) / r_L, alpha_G=(1 / t_sph_cold + 1 / t_slab) / r_G,
                speedup=r_G / r_L, F_charge=(1 / t_sph_cold + 1 / t_slab) * t_all_LCDM, td_Myr=td * KPC_KMS_GYR * 1e3)

def capacity(m, Rmax, tau):
    """angular momentum the charge inside Rmax can hold with v_rot = sqrt(tau) V_c (differential, local)
    compared with J_disk = 2 Rd Vflat Md ; plus Delta g / g produced by that rotation in the law."""
    R = m['R']; sel = R <= Rmax
    Vc = np.sqrt(m['g'] * R)
    dM = np.gradient(m['Mph_tot'], R)
    # spherical shell of radius r : <r sin theta> = pi r / 4
    L = np.trapezoid(dM[sel] * np.sqrt(tau) * Vc[sel] * np.pi * R[sel] / 4, R[sel])
    i = np.argmin(abs(R - 3 * m['Rd']))
    J = 2 * m['Rd'] * Vc[i] * m['Md']
    dgg = tau * (1 - 1 / m['nu']) / 2      # high-field estimate: psi(g(1-tau)) ~ psi(g)(1 - tau/2)
    j = np.argmin(abs(R - Rmax / 2))
    return L / J, dgg[j]

if __name__ == "__main__":
    z2 = model("z~2 clumpy disk", Md=5e10, Rd=3.0, hz=0.8, Mb=5e9, ab=0.5)
    mw = model("z=0 Milky Way", Md=5e10, Rd=2.6, hz=0.3, Mb=1e10, ab=0.6)

    print("\n=== Clump migration: rates per t_d (DSC09 disk friction vs charge/halo)")
    print(" model  R  b_min  mu   delta  t_mig,disk  t_sph(cold)  t_slab  t_LCDM-halo  alpha_L  alpha_G  F_charge/F_halo  speed-up  t_d[Myr]")
    for (nm, m) in [("z2", z2)]:
        for Rx in [3, 5, 8]:
            for b in [0.5, 1.0]:
                for mu in [0.01, 0.03]:
                    c = clump_channels(m, Rx, b, mu)
                    print(f" {nm} {Rx:3d} {b:4.1f} {mu:5.2f} {c['delta']:6.2f} {c['t_mig_disk']:8.1f} {c['t_sph']:10.0f} "
                          f"{c['t_slab']:8.0f} {c['t_L']:10.0f} {c['alpha_L']:8.3f} {c['alpha_G']:8.3f} {c['F_charge']:8.2f} "
                          f"{c['speedup']:8.3f} {c['td_Myr']:6.0f}")

    print("\n=== Angular-momentum capacity of the inner charge (v_rot^2 = tau V_c^2), in units of J_disk")
    for (nm, m) in [("z2", z2), ("MW", mw)]:
        for Rmax in [10, 20, 40]:
            for tau in [0.03, 0.1, 0.3]:
                c, dg = capacity(m, Rmax, tau)
                print(f" {nm} R<{Rmax:3d}  tau={tau:4.2f}  L_max/J_d={c:6.3f}   Delta g/g at Rmax/2 ~ -{dg:.3f}")

    print("\n=== Friction vs charge spin (cold medium, perturber on circular orbit at R, b_min)")
    print(" (V_rel = V(1 - s), F ~ ln(min(r, V_rel/omega)/b)/V_rel^2, omega ~ Omega ; resonance lost when V_rel < omega b)")
    for R, b in [(5, 0.7), (8, 1.0)]:
        for s in [0, 0.1, 0.17, 0.3, 0.5, 0.7, 0.85]:
            Vrel = 1 - s
            L = np.log(min(R, Vrel * R) / b)
            F = max(L, 0) / Vrel**2 / np.log(R / b)
            print(f"  R={R} b={b}  v_rot/V={s:4.2f}  F/F(s=0)={F:5.2f}")

    print("\n=== Bars: R(t) with d ln Omega_b/dt = -F Gamma, bar length fixed or growing as R_bar ~ Omega_b^-p")
    R0 = 1.2
    for RL in [1.3, 1.4, 1.6, 2.0, 2.4, 3.0]:
        row = []
        for F in [1.3, 2.0, 2.9]:
            for p in [0.0, 0.5]:
                # Lambda-CDM: R = R0 * (Om0/Om)^(1-p) ; GKR: Om0/Om -> (Om0/Om)^F
                x = (RL / R0)**(1 / (1 - p))
                row.append(R0 * x**(F * (1 - p)))
        print(f"  R_LCDM={RL:3.1f} -> GKR (F=1.3,p=0|.5; 2.0; 2.9): " + " ".join(f"{v:5.2f}" for v in row))

    print("\n=== Minor mergers (FMBK10 mean merger rate fit, coefficients quoted from memory: A=0.0104, "
          "alpha=0.133, beta=-1.995, gamma=0.263, eta=0.0993, xi~=9.72e-3)")
    A, al, be, ga, et, xt = 0.0104, 0.133, -1.995, 0.263, 0.0993, 9.72e-3
    def dN(xi, z, M=1e12):
        return A * (M / 1e12)**al * xi**be * np.exp((xi / xt)**ga) * (1 + z)**et
    for (x1, x2) in [(1/100, 1/30), (1/30, 1/10), (1/10, 1/3), (1/3, 1)]:
        N = quad(lambda z: quad(lambda x: dN(x, z), x1, x2)[0], 0, 2)[0]
        Nm = quad(lambda z: quad(lambda x: x * dN(x, z), x1, x2)[0], 0, 2)[0]
        print(f"  xi in [{x1:.3f},{x2:.3f}], 0<z<2, M=1e12: N = {N:.2f}  halo mass brought / M = {Nm:.3f}")
