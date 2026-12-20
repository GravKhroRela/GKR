"""Q3 (1256) : fond cosmique, histoire, production, Lyman-alpha sur la répulsion paire-paire, à m_p c^2 = 1 eV.
Sortie : v3_cosmo_out.txt
"""
import numpy as np, warnings
warnings.filterwarnings("ignore")
from lib1256 import *
from scipy.special import zeta

out = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

mpk = kg(mp_eV)
mt0 = 0.5
Tcmb = 2.7255
kTg0 = kB*Tcmb/eV                       # eV
n_gam0 = 2*zeta(3)/np.pi**2*(kTg0/hbarc_eVm)**3
n_t0 = 2*rho_bg0/mpk
p("=== (A) Inventaire ===")
p(f"n_paires aujourd'hui = {rho_bg0/mpk:.3e} m^-3 ; n_trios = {n_t0:.3e} ; n_gamma = {n_gam0:.3e} ; n_trios/n_gamma = {n_t0/n_gam0:.2f}")

p("\n=== (B) Trios non appariés (ou paires recouvrantes) : gaz de Fermi relativiste, w = P/(rho c^2) ===")
for z in [0, 100, 600, 1100, 3400, 1e4]:
    s = []
    for g in [2, 20, 64]:
        n = n_t0*(1+z)**3
        kF = (6*np.pi**2*n/g)**(1/3)*hbarc_eVm
        _, e, P = fermi_gas(kF, mt0, g)
        s.append(f"g={g}: pF/m_t c={kF/mt0:.3g}, w={P/e:.3g}")
    p(f"z = {z:6.0f} : " + " ; ".join(s))
p("Avec appariement à l'unitarité (non relativiste) l'énergie cinétique est multipliée par xi ~ 0,4-0,6 : même ordre.")

p("\n=== (C) Régime ultrarelativiste (z >> 600) : énergie cinétique minimale (Fermi) contre un neutrino ===")
for g in [2, 20, 64]:
    # en UR, eps = (3/4) n pF ; rapport à rho_gamma constant
    kF_over_T = (6*np.pi**2*(n_t0/n_gam0)*2*zeta(3)/np.pi**2/g)**(1/3)
    eps_over_T4 = 0.75*(n_t0/n_gam0)*2*zeta(3)/np.pi**2*kF_over_T
    rho_g = np.pi**2/15
    rho_nu1 = 7/8*(4/11)**(4/3)*rho_g
    p(f"g={g}: pF/kT_gamma = {kF_over_T:.2f} ; eps_Fermi/rho_gamma = {eps_over_T4/rho_g:.2f} ; Delta N_eff (équivalent) = {eps_over_T4/rho_nu1:.1f}")
p("Borne : Delta N_eff <~ 0,3 (Planck 2018, de mémoire) ; w(z_eq) < 1e-3 (critère de Li et al. 2014, vérifié).")

p("\n=== (D) Borne de taille dans le fond (paires serrées, 1/(k_F a) >= 1) ===")
for name, mt, eb in [("0,1 m_t", mp_eV/1.9, 0.1*mp_eV/1.9), ("liaison totale", 1.0, 1.0)]:
    a = a_scatt(mt, eb)
    for g in [2, 64]:
        npmax = (1/a)**3/(6*np.pi**2)*g/2
        z = (npmax*mpk/rho_bg0)**(1/3)-1
        p(f"{name:15s} g={g:2d} : a = {a*1e6:.3f} µm ; paires serrées seulement pour z < {z:.0f}")
z_eq = 3400
p(f"(z_eq ~ {z_eq}, recombinaison 1100)")

p("\n=== (E) Lyman-alpha et fond froid sur la répulsion paire-paire ===")
a_max_Lya = kappa_Lya*G*mpk**3/hbar**2
p(f"v27 : kappa_eq < 2e-9 kpc^2 -> a_pp < {a_max_Lya:.2e} m à 1 eV (∝ m^3 ; 1,4e-26 à 6 meV)")
rho_eq = rho_bg0*(1+z_eq)**3
kap_w = 1e-3*c**2/(2*np.pi*G*rho_eq)
p(f"w(z_eq) = 2 pi G kappa rho/c^2 < 1e-3 -> kappa_eq < {kap_w/kpc**2:.2f} kpc^2 -> a_pp < {kap_w*G*mpk**3/hbar**2:.2e} m")
# conversion Li et al. : lambda/(mc^2)^2 = 4 pi G kappa / c^4
lam_Li = 4e-17   # eV^-1 cm^3
lam_SI = lam_Li*1e-6/eV   # m^3/J
p(f"Li-Rindler-Daller-Shapiro 2014 : lambda/(mc^2)^2 <= 4e-17 eV^-1 cm^3 <-> kappa_eq <= {lam_SI*c**4/(4*np.pi*G)/kpc**2:.2f} kpc^2 (contrôle croisé)")
for name, mt, eb in [("E0", mt_of_eb(E0_eV), E0_eV), ("30 meV", mt_of_eb(0.03), 0.03), ("liaison totale", 1.0, 1.0)]:
    add = 0.6*a_scatt(mt, eb)
    kap = hbar**2*add/(G*mpk**3)
    w1100 = 2*np.pi*G*kap*rho_bg0*1101**3/c**2
    p(f"{name:15s}: a_dd = {add:.2e} m = {add/a_max_Lya:.1e} a_max(Lya) ; kappa_eq = {kap/kpc**2:.2e} kpc^2 = {kap/kap_w:.0f} x borne w(z_eq) ; w(1100) champ moyen = {w1100:.2g}")
# Weinberg
a_nat = a_max_Lya/hbarc_eVm   # eV^-1
f_min = np.sqrt(mp_eV/(16*np.pi*a_nat))
p(f"Suppression de Weinberg a = m/(16 pi f^2) : f >= {f_min/1e6:.3f} MeV à 1 eV (20,5-41 MeV à 12-6 meV en 1242 : f_min ∝ 1/m)")
p(f"  constituants M ~ f/0,277 (N=3) à f/0,716 (N=20) : {f_min/0.277/1e6:.2f}-{f_min/0.716/1e6:.2f} MeV ; taille ~ hbar/(M c) = {hbarc_eVm/(f_min/0.277)*1e15:.0f}-{hbarc_eVm/(f_min/0.716)*1e15:.0f} fm")
M3 = f_min/0.277
m0 = mp_eV**2/(5.17*M3)   # GMOR avec |<uu>| = B0 f^2, B0 = 5,17 M (calibrage NJL de 1242, N = 3)
p(f"  GMOR (calibrage NJL de 1242, N = 3) : masse nue m0 ~ {m0:.1e} eV, m0/M ~ {m0/M3:.1e} (1242 à 6-12 meV : ~1e-22)")
# estimation de Jeans grossière : k_J,phys = 1/sqrt(kappa) ; exiger k_J,comobile(z_eq) > 15 Mpc^-1
kapJ = (1/(15*(1+z_eq)))**2*1e6   # kpc^2
p(f"Estimation de Jeans grossière (k_J = 1/sqrt(kappa) physique, k_J comobile(z_eq) > 15 Mpc^-1) : kappa_eq < {kapJ:.1e} kpc^2 [ordre de grandeur]")

p("\n=== (F) Production Affleck-Dine (v27) à 1 eV ===")
Tosc = 15e12*np.sqrt(mp_eV)   # eV
gs = 106.75
s_ent = 2*np.pi**2/45*gs*Tosc**3       # eV^3
n_q = 0.44/mp_eV*s_ent
spacing = n_q**(-1/3)*hbarc_eVm
MPl = 1.220890e28
H = 1.66*np.sqrt(gs)*Tosc**2/MPl
p(f"T_osc = {Tosc/1e12:.0f} TeV ; n/s = 0,44 ; distance entre quanta = {spacing:.2e} m ; rayon de Hubble c/H = {hbarc_eVm/H:.2e} m")
p(f"taille minimale d'une paire de trios de 0,5 eV : {hbarc_eVm/0.5:.2e} m = {hbarc_eVm/0.5/spacing:.1e} distances ; {hbarc_eVm/0.5/(hbarc_eVm/H):.2f} rayon de Hubble")
for Nq in [0.13, 0.38]:
    x = (0.44/mp_eV/(0.38*Nq))**(2/3)
    p(f"opérateur |Psi|^10 : n/s = 0,38 N_q (M_UV/M_Pl,red)^(3/2) = 0,44 -> M_UV = {x:.2f} M_Pl,red (N_q = {Nq})")
for m in [6e-3, 1.2e-2]:
    xs = [(0.44/m/(0.38*Nq))**(2/3) for Nq in [0.38, 0.13]]
    p(f"  contrôle fenêtre v27 m = {m*1e3:.0f} meV : M_UV = {xs[0]:.0f}-{xs[1]:.0f} M_Pl,red (v27 : 40-130)")

open("v3_cosmo_out.txt", "w").write("\n".join(out) + "\n")
