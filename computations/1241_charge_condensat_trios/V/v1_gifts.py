"""Q3 - what the 'charge = condensate of trio pairs' reading would give, quantity by quantity, against the v27."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib1241 import *

out = []
P = out.append
dens = [("Milky Way at r_ex", SITES[1][1]), ("galactic 1e-22", 1e-22), ("dwarf centre", SITES[4][1])]

# 1. Gor'kov stiffness of the condensate vs K_u
P("1. Gor'kov stiffness of the charge condensate, K_A = (pi^2/4) hbar^2 rho/m^2 (1235), vs K_u = 4e29 J/m")
for m in [6e-3, 12e-3]:
    for name, rho in dens:
        KA = np.pi**2 / 4 * HBAR**2 * rho / kg(m) ** 2
        P(f"   m={m*1e3:4.1f} meV {name:18s} K_A = {KA:.2e} J/m  K_A/K_u = {KA/KU:.1e}")
P("   superfluid phase stiffness hbar^2 rho_s/m^2 is the same order and is already in L_Psi (Klein-Gordon)")

# 2. latent heat as a condensation energy per pair
P("\n2. latent heat sigma*^2 per pair vs the pair scale")
for m in [6e-3, 9e-3, 12e-3]:
    ls = kg(m) * SIGS**2 / EV
    P(f"   m={m*1e3:4.1f} meV  m sigma*^2 = {ls:.2e} eV ; / eps_p(0.56 meV) = {ls/EPS_P:.2e} ; / m c^2 = {SIGS**2/C**2:.2e}")

# 3. residual pair-pair repulsion vs cohesion and the Lyman-alpha bound
P("\n3. residual pair-pair repulsion (a_dd = 0.6 a_s, Petrov-Salomon-Shlyapnikov) mapped on kappa_eq = hbar^2 a/(G m^3)")
P(f"   targets: kappa = 0.1 kpc^2 (cohesion) ; v27 Lyman-alpha bound kappa_eq < 2e-9 kpc^2")
for m in [6e-3, 9e-3, 12e-3]:
    for eb in [EPS_P, E_CARRIER]:
        mt = (m + eb) / 2
        a = 0.6 * a_scatt(mt, eb)
        ke = kappa_eq_from_a(a, m)
        sigm = 8 * np.pi * a**2 / kg(m) * 10  # m^2/kg -> cm^2/g : 1 m^2/kg = 10 cm^2/g
        RTF = np.pi * np.sqrt(ke)
        P(f"   m={m*1e3:4.1f} meV eps_b={eb*1e3:4.2f} meV  a_dd={a*1e6:6.1f} um  kappa_eq={ke/KPC**2:.2e} kpc^2 (x{ke/KAPPA_LYA:.1e} the Lya bound)  sigma/m={sigm:.1e} cm^2/g  R_TF=pi sqrt(kappa_eq)={RTF/KPC/1e6:.2e} Gpc")
    P(f"      required: a for kappa=0.1 kpc^2 : {a_from_kappa(KAPPA, m):.2e} m ; a for the Lya bound : {a_from_kappa(KAPPA_LYA, m):.2e} m ; a for sigma/m = 1 cm^2/g : {np.sqrt(0.1*kg(m)/(8*np.pi)):.2e} m")
    # lattice reading (pepites): repulsion w ~ hopping on a lattice step ell = hbar c / sqrt(2 E tau), E = 2.7 meV, tau = E/12
    E = E_CARRIER; tau = E / 12
    ell = HBARC / np.sqrt(2 * E * tau * EV**2)
    P(f"      pepites lattice step ell = hbar c/sqrt(2 E tau) with E = 2.7 meV, tau = E/12: {ell*1e6:.0f} um ; pairs per site n ell^3 at 1e-22 kg/m^3: {1e-22/kg(m)*ell**3:.1e} ; at the cosmic mean: {RHOBAR/kg(m)*ell**3:.2f}")
# pseudo-Goldstone estimate (order of magnitude, a ~ m/(16 pi f^2) in natural units)
for m in [6e-3, 12e-3]:
    a_max = a_from_kappa(KAPPA_LYA, m) / HBARC * EV  # in eV^-1 ... a[m]/(hbar c [eV m]) -> eV^-1
    a_max = a_from_kappa(KAPPA_LYA, m) / (HBARC / EV)
    f = np.sqrt(m / (16 * np.pi * a_max))
    P(f"   pseudo-Goldstone pair (a ~ m/(16 pi f^2), order of magnitude): Lya bound needs f >~ {f/1e6:.0f} MeV for m = {m*1e3:.0f} meV")

# 4. mean-field pressure in a galaxy for natural a
P("\n4. mean-field pressure 2 pi hbar^2 a n^2/m of the pairs vs rho sigma^2 (a = 0.6 a_s, eps_b = 0.56 meV)")
for m in [6e-3, 12e-3]:
    a = 0.6 * a_scatt((m + EPS_P) / 2, EPS_P)
    for name, rho in dens:
        n = rho / kg(m)
        Pmf = 2 * np.pi * HBAR**2 * a * n**2 / kg(m)
        sig = 150e3 if 'dwarf' not in name else 10e3
        P(f"   m={m*1e3:4.1f} meV {name:18s} P_mf/(rho sigma^2) = {Pmf/(rho*sig**2):.1e}")

# 5. normal component, binding-energy density, equivalence principle
P("\n5. normal component (broken pairs), binding energy, equivalence principle")
for m in [6e-3, 12e-3]:
    for sig in [10e3, 150e3]:
        x = EPS_P * EV / (kg(m) * sig**2)
        P(f"   m={m*1e3:4.1f} meV sigma={sig/1e3:5.0f} km/s : eps_p/(m sigma^2) = {x:.2e} -> broken fraction ~ exp(-{x:.1e}) = 10^({-x/np.log(10):.1e})")
    P(f"   m={m*1e3:4.1f} meV binding fraction eps_p/(m c^2) = {EPS_P/m:.3f} (counted in both inertial and gravitational mass)")
    for name, rho in dens:
        eb_dens = rho / kg(m) * EPS_P * EV
        P(f"      {name:18s} binding energy density {eb_dens:.2e} J/m^3 = {eb_dens/PI0:.1e} Pi0 = {eb_dens/EPS_L:.1e} eps_L")

# 6. condensation window (repulsion w ~ 2-3 t_p at half filling) vs the Lyman-alpha bound
P("\n6. lattice reading of the window: pairs hop t_p on a cubic lattice of step ell, NN repulsion w = 2.5 t_p")
P("   mean-field contact g = z w ell^3 (z = 6) = 4 pi hbar^2 a_eff/m with m = hbar^2/(2 t_p ell^2)  ->  a_eff = 15 ell/(8 pi) = %.3f ell" % (15/(8*np.pi)))
for m in [6e-3, 12e-3]:
    a_l = a_from_kappa(KAPPA_LYA, m)
    ell = a_l / (15 / (8 * np.pi))
    tp = HBAR**2 / (2 * kg(m) * ell**2) / EV
    P(f"   m={m*1e3:4.1f} meV: Lya bound needs ell < {ell:.1e} m ({ell/1.616e-35:.1e} Planck lengths), hence t_p > {tp:.1e} eV ; half filling would then mean rho ~ {0.5/ell**3*kg(m):.1e} kg/m^3")
    for name, rho in dens:
        ell_half = (0.5 * kg(m) / rho) ** (1 / 3)
        P(f"      half filling at {name:18s}: ell = {ell_half*1e6:6.2f} um -> a_eff = {0.597*ell_half:.1e} m, kappa_eq = {kappa_eq_from_a(0.597*ell_half, m)/KPC**2:.1e} kpc^2")
P("   -> at the densities of galaxies the window and the Lyman-alpha bound are incompatible by ~20 orders; in a dilute lattice the window")
P("      is irrelevant and only 0 < a_pp < ~1e-25 m remains, a separate fine tuning")

open(__file__.replace('.py', '_out.txt'), 'w').write("\n".join(out) + "\n")
print("\n".join(out))
