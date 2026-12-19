"""Q3-Q4 - what the charge becomes, and the gifts and prices (orders of magnitude).

(A) contact: Weinberg I=2 repulsion versus kappa = 0.1 kpc^2 and the Lyman-alpha bound ; neutral (axion-like) attraction
(B) cold dust: sound speed, quantum Jeans length, tilt angle
(C) sigma_*^2 read as a phase-dependent pion mass: vacuum-energy price
(D) K_u read as a chiral stiffness f_u^2
(E) vacuum condensation energy of the trio sector versus eps_Lambda and Pi0
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import quad
from lib1242 import *

out = []
P = out.append

fmin = {6e-3: 41.0e6, 9e-3: 27.4e6, 12e-3: 20.5e6}     # from v1_gate_out.txt

# ---------------- (A) ----------------
P("(A) Contact interaction of the condensate")
for mp in [6e-3, 12e-3]:
    a_k = a_from_kappa(KAPPA, mp)
    f_k = np.sqrt(mp * HBARC_EVM / (16 * np.pi * a_k))
    P(f"   m_p = {mp*1e3:.0f} meV: kappa = 0.1 kpc^2 would need a = {a_k:.1e} m, i.e. f = {f_k/1e3:.1f} keV ;"
      f" that contact would act in both phases: kappa_eq/bound = {0.1/2e-9:.0e}")
    for fval in [fmin[mp], 1e8, 1e9]:
        a = a_weinberg_I2(mp, fval)
        ke = kappa_eq_from_a(a, mp) / KPC**2
        rtf = np.pi * np.sqrt(kappa_eq_from_a(a, mp))
        P(f"     f = {fval/1e6:7.1f} MeV: a(I=2) = {a:.2e} m, kappa_eq = {ke:.1e} kpc^2 (repulsive) ; Thomas-Fermi radius pi sqrt(kappa_eq) = {rtf/PC:.2e} pc")
    # neutral real pseudo-Goldstone, potential -f^2 m^2 cos(phi/f): lambda_4 = -m^2/f^2 -> a = -m/(32 pi f^2)
    fval = fmin[mp]
    a_att = mp / (32 * np.pi * fval**2) * HBARC_EVM
    Mmax = 1.012 * HBAR / np.sqrt(G * kg(mp) * a_att)
    P(f"     neutral (misalignment-like) condensate: attractive a = -m/(32 pi f^2) = -{a_att:.1e} m ;"
      f" max soliton mass ~1.012 hbar/sqrt(G m |a|) = {Mmax:.1e} kg = {Mmax/MSUN:.1e} Msun (collapse) [Ca, formula from memory]")
P("   -> only a CHARGED (isospin- or baryon-number-polarised) condensate is repulsive (pure I=2); neutral mixtures bring the I=0 attraction.")

# ---------------- (B) ----------------
P("\n(B) Cold dust")
for mp in [6e-3, 12e-3]:
    fval = fmin[mp]
    for name, rho in SITES:
        rho4 = rho_to_eV4(rho)
        n4 = rho4 / mp
        cs2 = n4 / (4 * fval**2 * mp)          # g n / m
        lamJ = (np.pi * HBAR**2 / (G * rho * kg(mp) ** 2)) ** 0.25
        P(f"   m_p={mp*1e3:.0f} meV {name:20s}: c_s = {np.sqrt(cs2)*C:.1e} m/s ; quantum Jeans length {lamJ/PC:.1e} pc")

# ---------------- (C) sigma_*^2 ----------------
P("\n(C) sigma_*^2 as a phase-dependent pion mass, delta m/m = sigma_*^2/c^2")
dm = SIGS**2 / C**2
P(f"   sigma_*^2/c^2 = {dm:.2e} ; m_p sigma_*^2 = {6e-3*dm:.1e}-{12e-3*dm:.1e} eV per quantum")
Pi0_4 = J_to_eV4(PI0)
for mp in [6e-3, 12e-3]:
    fval = fmin[mp]
    dvac = 2 * fval**2 * mp**2 * dm          # delta(m0 |<psibar psi>|) = delta(f^2 m^2)
    lat = rho_to_eV4(1e-22) * dm
    P(f"   m_p={mp*1e3:.0f} meV, f={fval/1e6:.0f} MeV: vacuum shift 2 f^2 m^2 (dm/m) = {dvac:.1e} eV^4 = {dvac/Pi0_4:.1e} Pi0 ;"
      f" latent heat sigma_*^2 rho at 1e-22 kg/m^3 = {lat/Pi0_4:.1e} Pi0")
P("   -> a lambda-dependent pion mass carries a density-independent vacuum term ~1e20 Pi0: sigma_*^2 cannot come from it [Ca]")

# ---------------- (D) K_u ----------------
P("\n(D) K_u as a chiral stiffness f_u^2 (energy per length)")
KU_eV_per_m = KU / EV
fu = np.sqrt(KU_eV_per_m * HBARC_EVM)
P(f"   K_u = {KU:.1e} J/m -> f_u = sqrt(K_u hbar c) = {fu:.2e} eV = {fu/1e9:.1e} GeV")
for mp in [6e-3, 12e-3]:
    fval = fmin[mp]
    P(f"   trio chiral stiffness f^2 at f = {fval/1e6:.0f} MeV: {fval**2/HBARC_EVM*EV:.1e} J/m = {fval**2/HBARC_EVM*EV/KU:.1e} K_u")
P(f"   Planck energy {np.sqrt(HBAR*C**5/G)/EV/1e9:.2e} GeV ; f_u/E_Planck = {fu/(np.sqrt(HBAR*C**5/G)/EV):.1e}")

# ---------------- (E) vacuum energies ----------------
P("\n(E) Condensation energy of the trio chiral vacuum (NJL mean field, N = 3, Lambda/M = 1.879) versus eps_Lambda, Pi0")
N, Nf = 3, 2
Mq, Lam = 1.0, 631.4 / 336.0
I1 = njl_I1(Mq, Lam)
Gc = 1 / (8 * N * Nf * I1)
e_sea = lambda Mx: -2 * N * Nf * quad(lambda p: p * p * (np.sqrt(p * p + Mx * Mx) - p), 0, Lam)[0] / (2 * np.pi**2)
e_cond = e_sea(Mq) + Mq**2 / (4 * Gc)          # relative to M = 0
P(f"   epsilon_cond = {e_cond:.4e} M^4 (negative: condensed vacuum lower)")
eL4 = J_to_eV4(EPS_L)
for mp in [6e-3, 12e-3]:
    Mc = fmin[mp] / 0.277
    ec = abs(e_cond) * Mc**4
    P(f"   M = {Mc/1e6:.0f} MeV: |eps_cond| = {ec:.1e} eV^4 = {ec/eL4:.1e} eps_Lambda = {ec/Pi0_4:.1e} Pi0 ; f^2 m_p^2 (GMOR term) = {fmin[mp]**2*mp**2/eL4:.1e} eps_Lambda")
P(f"   eps_Lambda^(1/4) = {eL4**0.25*1e3:.2f} meV ; Pi0^(1/4) = {Pi0_4**0.25*1e3:.3f} meV")
P("   -> the trio vacuum brings ~1e41-1e42 eps_Lambda of condensation energy and ~1e21 eps_Lambda in the GMOR term:")
P("      the usual cosmological-constant cancellation (as for QCD), not a gift ; any lambda-dependence must be < ~1e-46 relative.")

open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "v3_charge_gifts_out.txt"), "w").write("\n".join(out) + "\n")
print("\n".join(out))
