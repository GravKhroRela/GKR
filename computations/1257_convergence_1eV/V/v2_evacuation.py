"""
1257 / V -- Q2 : autres voies d'evacuation de la chaleur a mc^2 = 1 eV.
Lancer : python3 -I -B v2_evacuation.py > v2_evacuation_out.txt
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib1257 import *

V = 175e3; Mb = V**4 / (G * a0); m = 1.0; M = mass(m)
r_ex = 180 * kpc; R_w = 440 * kpc; Mc = V**2 * r_ex / G
eps_b = sst**2 + V**2

def T_eq(e, Rb, mm=m):
    Vb = 4 / 3 * np.pi * Rb**3
    kT = kT_from_u(mm, e * Mc / Vb)
    return kT, mass(mm) * nT(mm, kT) * Vb / Mc

print("=== 0. Seuil de retention par la marche : eta = m eps_b / kT ; kT/m ~ m^-8/5 (a chaleur et volume fixes)")
for name, e in (("herite", 0.75 * V**2), ("paroi", sst**2 + 0.75 * V**2)):
    for box, Rb in (("coeur r_ex=180", r_ex), ("coeur r_ex=360", 360 * kpc), ("dom R_w=440", R_w)):
        Mc_loc = V**2 * min(Rb, 360 * kpc) / G if box.startswith("coeur") else Mc
        Vb = 4 / 3 * np.pi * Rb**3
        kT = kT_from_u(1.0, e * Mc_loc / Vb); eta1 = eps_b * mass(1.0) / kT
        m_eta = lambda eta: (eta / eta1)**(5 / 8)
        print(f" {name:6s} {box:15s}: eta(1 eV)={eta1:.2f} ; m(eta=1)={m_eta(1):.2f} eV, m(eta=3)={m_eta(3):.2f} eV, m(eta=5)={m_eta(5):.2f} eV")

print("\n=== a. Refroidissement par detente (adiabatique, gaz de Bose sature : S ~ V T^3/2, T ~ Vol^-2/3)")
for name, e in (("herite", 0.75 * V**2), ("paroi", sst**2 + 0.75 * V**2)):
    kT0, fn0 = T_eq(e, r_ex)
    for e_tol in (0.02 * V**2, 0.07 * V**2):
        # cible : chaleur residuelle e_tol (Q3) ; a f_n... on demande kT1 tel que energie = e_tol a meme entropie -> T^5/2 Vol ~ E, T^3/2 Vol = S const
        # E ~ T * S  => T1/T0 = e_tol/e ; Vol1/Vol0 = (T0/T1)^{3/2}
        vol = (e / e_tol)**1.5
        print(f" {name}: e={e/V**2:.2f} V^2 -> e_tol={e_tol/V**2:.2f} V^2 : detente en volume x{vol:.0f}, en rayon x{vol**(1/3):.1f}")

print("\n=== b. Rotors et horloge")
print(" Etage II : polarisations fixees par stationnarite sur chaque tranche (aucun terme cinetique) -> capacite calorifique nulle.")
print(" Modes transverses de la polarisation du vide (v27 l.569) : transverses ; la charge irrotationnelle est longitudinale (Gauss).")
# rayonnement d'horloge / gravitationnel : couplage (m/M_Pl)^2
MPl_eV = 1.2209e28
coup = (m / MPl_eV)**2
kT, fn = T_eq(0.75 * V**2, r_ex); v = np.sqrt(kT / M)
n_n = fn * Mc / (4 / 3 * np.pi * r_ex**3) / M
rate = n_n * sigma_contact(m) * v * 1e3   # collisions/s avec un gain de Bose genereux 1e3
frac = coup * (v / c)**4
alpha_kh = 5e-6
print(f" (m/M_Pl)^2 = {coup:.1e} ; perte relative par collision <~ (m/M_Pl)^2 (v/c)^4 / alpha = {frac/alpha_kh:.1e} ; "
      f"taux de collision <~ {rate:.1e} /s ; temps de refroidissement >~ {1/(rate*frac/alpha_kh)/Gyr:.1e} Gyr")

print("\n=== c. Evaporation hors du domaine (deja chiffree en v1) : cout en masse e/(eps_b + 1.284 kT/m) [normale seule, borne basse] a e/eps_b [melange]")
for name, e in (("herite", 0.75 * V**2), ("1110", 0.7 * sst**2), ("paroi", sst**2 + 0.75 * V**2)):
    for box, Rb in (("coeur", r_ex), ("dom", R_w)):
        kT, fn = T_eq(e, Rb)
        print(f" {name:6s} {box:5s}: f_n={fn:.2f}, cout {e/(eps_b+1.284*kT/M):.2f}-{min(e/eps_b,1):.2f} ; "
              f"scenario 1111-B (fuite des seuls quanta normaux) coute ~0.9 f_n = {0.9*fn:.2f}")
print(" Fenetre de section efficace qui rouvrirait 1111-B a 1 eV (tau_coeur>=1 et fuite diffusive <= 13.8 Gyr) :")
kT, fn = T_eq(0.75 * V**2, r_ex); vbar = np.sqrt(8 * kT / M / np.pi)
smin = 4 * np.pi * G * r_ex / V**2
smax = t_age * vbar / 0.6 * 4 * np.pi * G / V**2
print(f"   {cm2g(smin):.1e} <= sigma/m <= {cm2g(smax):.1e} cm2/g, contre {cm2g(sig_m(1.0)):.1e} (contact v27) : "
      f"facteur {sig_m(1.0)/smax:.1e} ; kappa_eff/kappa <= {np.sqrt(smax/sig_m(1.0)):.1e} ; mais cout = f_n = {fn:.2f} de toute facon")

print("\n=== c'. Contre-courant (la normale sort sans entrainer le condensat) : w < v_Landau ~ c_s = V sqrt(kappa)/r")
print("     t_cc ~ U/(4 pi r^2 * 2.5 P_n c_s) = r/(5 c_s) = r^2/(5 V sqrt(kappa))  (independant de m)")
for r_kpc in (10, 20, 50, 100, 180, 300):
    r = r_kpc * kpc; cs = V * np.sqrt(kappa) / r
    print(f"   r={r_kpc:4d} kpc : c_s={cs/1e3:.2f} km/s, t_cc={r/(5*cs)/Gyr:8.2f} Gyr")
print("     Au-dela : la normale entraine le condensat (frottement, lpm ~1e-10 kpc) -> ecoulement d'ensemble de la charge.")
# temps d'expansion hydrodynamique de la charge chaude non tenue
for name, e in (("herite", 0.75 * V**2), ("paroi", sst**2 + 0.75 * V**2)):
    print(f"   expansion d'ensemble non tenue, {name}: t ~ r_ex/sqrt(e) = {r_ex/np.sqrt(e)/Gyr:.2f} Gyr")

print("\n=== d. Phonons de Bogoliubov du condensat")
for r_kpc in (10, 50, 180):
    r = r_kpc * kpc; cs = V * np.sqrt(kappa) / r
    kc = M * cs / hbar
    ratio = (kc * lam_T(m, kT))**3 / (6 * np.pi**2 * zeta52 * 1.5)
    print(f"   r={r_kpc:4d} kpc : c_s={cs/1e3:.2f} km/s, hbar k_c=m c_s, part de la chaleur dans les phonons ~ {ratio:.1e}, "
          f"traversee r/c_s = {r/cs/Gyr:.1e} Gyr")
print("   Les phonons ne quittent pas le condensat (c_s -> 0 au bord) : pas de canal de sortie.")

print("\n=== e. Auto-interaction lambda_4 a la borne Lyman-alpha (kappa_eq <= 2e-9 kpc^2) : ajoute des collisions, ne sort pas la chaleur")
print(f"   sigma/m(1 eV) <= {cm2g(sig_m(1.0, 2e-9*kpc**2)):.2f} cm2/g")
