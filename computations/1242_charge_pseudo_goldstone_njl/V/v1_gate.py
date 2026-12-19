"""Q1 - gate G0 of 1241 for a pseudo-Goldstone pair (NJL / chiral perturbation theory).

(A) Weinberg scattering lengths (check against the published soft-pion numbers).
(B) Son-Stephanov equation of state near onset -> dilute Bose gas with a = m/(16 pi f^2).
(C) NJL calibration (QCD-like) and GMOR.
(D) f_min from the Lyman-alpha bound ; table (f, M, m0) for m_p = 6-12 meV.
(E) the four G0 criteria at the GKR densities.
(F) hidden thermal sector: condensate fraction, w at z = 1100, Delta N_eff.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import quad
from scipy.special import zeta
from lib1242 import *

out = []
P = out.append

# ---------------- (A) Weinberg ----------------
mpi, fpi = 139.57e6, 92.4e6
a00 = 7 * mpi**2 / (32 * np.pi * fpi**2)
a02 = -mpi**2 / (16 * np.pi * fpi**2)
P("(A) Weinberg 1966, leading order (f = 92.4 MeV convention):")
P(f"   a_0^0 m = 7 m^2/(32 pi f^2) = {a00:.4f}  (published soft-pion value 0.1588)")
P(f"   a_0^2 m = -m^2/(16 pi f^2) = {a02:.5f} (published -0.04537)")
P("   -> pi+ pi+ is pure I=2: |a| = m/(16 pi f^2), repulsive. I=0 (present in neutral mixtures) is attractive.")

# ---------------- (B) Son-Stephanov EOS ----------------
P("\n(B) Son-Stephanov: P(mu) = (f^2 mu^2/2)(1 - m^2/mu^2)^2, n = f^2 mu (1 - m^4/mu^4), cos(alpha) = m^2/mu^2")
m, f = 1.0, 3.0
for d in [1e-2, 1e-3, 1e-4, 1e-5]:
    mu = m + d
    Pmu = 0.5 * f**2 * mu**2 * (1 - m**2 / mu**2) ** 2
    n = f**2 * mu * (1 - m**4 / mu**4)
    h = 1e-7 * d
    n_num = (0.5 * f**2 * (mu + h) ** 2 * (1 - m**2 / (mu + h) ** 2) ** 2
             - 0.5 * f**2 * (mu - h) ** 2 * (1 - m**2 / (mu - h) ** 2) ** 2) / (2 * h)
    g_eff = d / n               # mu_NR = g n
    a_eff = m * g_eff / (4 * np.pi)
    P(f"   mu-m = {d:.0e}: n/(dP/dmu) = {n/n_num:.8f} ; g_eff*4f^2 = {g_eff*4*f**2:.6f} ; "
      f"a_eff/(m/16 pi f^2) = {a_eff/(m/(16*np.pi*f**2)):.6f} ; P/(g n^2/2) = {Pmu/(0.5*n**2/(4*f**2)):.6f}")
P("   -> near onset the pion condensate is a dilute repulsive Bose gas with g = 1/(4 f^2), i.e. a = m/(16 pi f^2) = |a_0^2| [D, N]")

# ---------------- (C) NJL calibration ----------------
P("\n(C) NJL (3-momentum cutoff, Nf = 2). Chiral-limit QCD-like set: N = 3, Lambda/M = 631.4/336:")
N = 3
M = 336e6
Lam = 631.4e6
f2 = njl_fpi2(M, Lam, N)
cond = njl_condensate(M, Lam, N)
P(f"   f = {np.sqrt(f2)/1e6:.2f} MeV ; |<uu>|^(1/3) = {cond**(1/3)/1e6:.1f} MeV ; B0 = |<uu>|/f^2 = {cond/f2/1e6:.0f} MeV = {cond/f2/M:.2f} M")
m0 = 5.5e6
P(f"   GMOR with m0 = 5.5 MeV: m_pi = sqrt(2 m0 |<uu>|/f^2) = {np.sqrt(2*m0*cond/f2)/1e6:.1f} MeV (QCD 138-140)")
# GL2 from gap equation and check
GL2 = 1 / (8 * N * 2 * njl_I1(M, Lam)) * Lam**2
Mchk = njl_mass_from_coupling(GL2, Lam, N)
P(f"   critical-coupling check: G Lambda^2 = {GL2:.3f} ; (G Lambda^2)_crit = {Lam**2/(8*N*2*Lam**2/(8*np.pi**2)):.3f} ; gap solution M = {Mchk/1e6:.2f} MeV")
P(f"   -> the chiral channel is supercritical by {GL2/(np.pi**2/(N*2)) - 1:.2f} (relative) : f > 0 needs a FINITE distance to threshold")
ratio_fM = {}
for Nn in [3, 20, 64]:
    ratio_fM[Nn] = np.sqrt(njl_fpi2(1.0, Lam / M, Nn))
    P(f"   N = {Nn:2d}: f/M = {ratio_fM[Nn]:.3f} ; B0/M = {njl_condensate(1.0, Lam/M, Nn)/njl_fpi2(1.0, Lam/M, Nn):.2f}")

# ---------------- (D) f_min from Lyman-alpha ----------------
P("\n(D) Lyman-alpha bound kappa_eq < 2e-9 kpc^2 -> a_pp < a_max(m) ; Weinberg a = m/(16 pi f^2) -> f_min")
fmin = {}
for mp in M_WINDOW:
    amax = a_from_kappa(KAPPA_LYA, mp)
    fm = np.sqrt(mp * HBARC_EVM / (16 * np.pi * amax))
    fmin[mp] = fm
    P(f"   m_p = {mp*1e3:4.1f} meV: a_max = {amax:.2e} m ; f_min = {fm/1e6:.1f} MeV")

P("\n   Parameter table (N = 3 QCD-like ratios ; N = 20 in brackets). m0 = m_p^2 f^2/(2|<psibar psi>|) [GMOR]")
B0_over_M = {Nn: njl_condensate(1.0, Lam / M, Nn) / njl_fpi2(1.0, Lam / M, Nn) for Nn in [3, 20]}
for mp in [6e-3, 12e-3]:
    for fval in [fmin[mp], 1e8, 1e9, 1e12]:
        row = []
        for Nn in [3, 20]:
            Mc = fval / ratio_fM[Nn]
            m0 = mp**2 / (2 * B0_over_M[Nn] * Mc)
            row.append((Mc, m0))
        a = a_weinberg_I2(mp, fval)
        size = HBARC_EVM / row[0][0]
        P(f"   m_p={mp*1e3:4.1f} meV f={fval/1e6:9.1f} MeV: M={row[0][0]/1e6:9.1f} [{row[1][0]/1e6:9.1f}] MeV ; "
          f"m0={row[0][1]:.1e} [{row[1][1]:.1e}] eV ; m0/M={row[0][1]/row[0][0]:.1e} ; size 1/M={size:.1e} m ; "
          f"a={a:.1e} m ; a/size = m M/(16 pi f^2) = {a/size:.1e}")

# ---------------- (E) G0 criteria ----------------
P("\n(E) G0 criteria at the GKR densities (f = f_min ; constituent size r = 1/M, N = 3)")
for mp in [6e-3, 12e-3]:
    fval = fmin[mp]
    Mc = fval / ratio_fM[3]
    r = HBARC_EVM / Mc
    P(f"   m_p = {mp*1e3:.0f} meV, f = {fval/1e6:.1f} MeV, M = {Mc/1e6:.0f} MeV, r = {r:.1e} m, lambda_C(pair) = {HBARC_EVM/mp*1e6:.1f} um")
    for name, rho in SITES:
        n_SI = rho / kg(mp)
        d = n_SI ** (-1 / 3)
        rho4 = rho_to_eV4(rho)
        n4 = rho4 / mp                  # eV^3
        dmu = n4 / (4 * fval**2)        # mu - m
        w = n4 / (8 * fval**2 * mp)     # P/rho of the condensate
        sin2a = n4 / (fval**2 * mp)     # tilt angle of the vacuum
        P(f"     {name:20s}: spacing {d:.1e} m ; n r^3 = {n_SI*r**3:.1e} ; (mu-m)/m = {dmu/mp:.1e} ; "
          f"w = {w:.1e} ; tilt alpha = {np.sqrt(sin2a):.1e} rad")
    rho1100 = RHOBAR * 1101**3
    n4 = rho_to_eV4(rho1100) / mp
    P(f"     background z=1100 (rho = {rho1100:.2e} kg/m^3): condensate w = {n4/(8*fval**2*mp):.1e} ; n r^3 = {rho1100/kg(mp)*r**3:.1e}")
    a = a_weinberg_I2(mp, fval)
    P(f"     contact: a = {a:.2e} m ; kappa_eq = {kappa_eq_from_a(a, mp)/KPC**2:.2e} kpc^2 (bound 2e-9) ; "
      f"sigma/m = 8 pi a^2/m = {8*np.pi*a**2/kg(mp)*10:.1e} cm^2/g")

P("\n   Crossover to the 'BCS side' (constituent Fermi sea) when mu ~ M: energy density ~ f^2 M^2")
for mp in [6e-3, 12e-3]:
    fval = fmin[mp]; Mc = fval / ratio_fM[3]
    e_cross = fval**2 * Mc**2
    P(f"   m_p = {mp*1e3:.0f} meV: f^2 M^2 = {e_cross:.1e} eV^4 = {e_cross/J_to_eV4(EPS_L):.1e} eps_Lambda ; "
      f"dwarf centre rho c^2 = {rho_to_eV4(7e-21):.1e} eV^4 -> ratio {e_cross/rho_to_eV4(7e-21):.1e}")

# ---------------- (F) hidden thermal sector ----------------
P("\n(F) Hidden thermal sector at temperature T_h = r T_gamma (charged pair at mu = m, neutral Goldstones at mu = 0)")


def thermal_charged(T, m):
    """complex boson at mu = m: net charge density, energy density, pressure (natural units, eV)"""
    def fp(p):
        E = np.sqrt(p * p + m * m)
        return 1 / np.expm1((E - m) / T)

    def fm(p):
        E = np.sqrt(p * p + m * m)
        return 1 / np.expm1((E + m) / T)
    pmax = 60 * T + 10 * np.sqrt(m * T)
    nq = quad(lambda p: p * p * (fp(p) - fm(p)), 0, pmax, limit=400)[0] / (2 * np.pi**2)
    e = quad(lambda p: p * p * np.sqrt(p * p + m * m) * (fp(p) + fm(p)), 0, pmax, limit=400)[0] / (2 * np.pi**2)
    pr = quad(lambda p: p**4 / (3 * np.sqrt(p * p + m * m)) * (fp(p) + fm(p)), 0, pmax, limit=400)[0] / (2 * np.pi**2)
    return nq, e, pr


for mp in [6e-3, 12e-3]:
    for Ns in [3, 5]:
        for r in [1.0, 0.4, 0.1]:
            z = 1100
            Tg = KB * T_CMB * (1 + z) / EV
            Th = r * Tg
            ntot = rho_to_eV4(RHOBAR * (1 + z) ** 3) / mp
            nq, e_ch, p_ch = thermal_charged(Th, mp)
            e_neu = (Ns - 2) * np.pi**2 / 30 * Th**4
            p_neu = e_neu / 3
            n_cond = ntot - nq
            rho_c = mp * n_cond
            w_all = (p_ch + p_neu) / (rho_c + e_ch + e_neu)
            dNeff = 0.5714 * Ns * (11 / 4) ** (4 / 3) * r**4
            # today, non-relativistic BEC criterion (T_h kept proportional to T_gamma: conservative)
            T0 = r * KB * T_CMB / EV
            n0 = rho_to_eV4(RHOBAR) / mp
            ncrit = zeta(1.5) * (mp * T0 / (2 * np.pi)) ** 1.5
            P(f"   m_p={mp*1e3:4.1f} meV N_s={Ns} r={r:3.1f}: z=1100 condensed fraction {n_cond/ntot:.6f}, "
              f"w(hidden incl. radiation) = {w_all:.1e} ; Delta N_eff = {dNeff:.2f} ; today condensed fraction >= {max(0,1-ncrit/n0):.3f}")
P("   charge quanta per photon today: " + ", ".join(
    f"{mp*1e3:.0f} meV: {rho_to_eV4(RHOBAR)/mp/(2*zeta(3)/np.pi**2*(KB*T_CMB/EV)**3):.0f}" for mp in M_WINDOW))

open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "v1_gate_out.txt"), "w").write("\n".join(out) + "\n")
print("\n".join(out))
