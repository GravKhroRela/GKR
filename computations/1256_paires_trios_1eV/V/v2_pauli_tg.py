"""Q2 (1256) : Pauli, Tremaine-Gunn, répulsion résiduelle des dimères, liaison minimale.
Sortie : v2_pauli_tg_out.txt
"""
import numpy as np, warnings
warnings.filterwarnings("ignore")
from lib1256 import *

out = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

mt0 = 0.5  # eV, trio nominal

p("=== (A) Trios non appariés : pression de Pauli (gaz de Fermi relativiste idéal, borne inférieure) ===")
for env, rho, sig in ENV[2:]:
    s = []
    for g in [2, 20, 64]:
        kF = kF_trios(rho, g=g) * hbarc_eVm          # eV
        n, e, P = fermi_gas(kF, mt0, g)
        P_SI = P * eV / hbarc_eVm**3                     # eV^4 -> J/m^3
        s.append(f"g={g}: P_F/(rho sigma^2) = {P_SI/(rho*sig**2):.2e}")
    p(f"{env:20s} (sigma = {sig/1e3:.0f} km/s): " + " ; ".join(s))

p("\n=== (B) Tremaine-Gunn (maximum de l'espace des phases d'une maxwellienne <= g/h^3) ===")
h = 2*np.pi*hbar
for env, rho, sig in ENV[2:]:
    s = []
    for g in [2, 20, 64]:
        m4 = rho * h**3 / (g * (2*np.pi*sig**2)**1.5)
        m_TG = m4**0.25 * c**2 / eV
        s.append(f"g={g}: m >= {m_TG:.0f} eV")
    p(f"{env:20s} (sigma = {sig/1e3:.0f} km/s): " + " ; ".join(s))
p("Alvey et al. 2021 (vérifié) : m >= 0,13 keV (95 %), indépendant du modèle ; trio de 0,5 eV : facteur",
  f"{130/0.5:.0f} en dessous.")

p("\n=== (C) Paires serrées : la contrainte de Pauli devient (i) n a^3 < 1 et (ii) la répulsion dimère-dimère a_dd = 0,6 a ===")
cases = [("E0", E0_eV), ("sqrt24 E0", E0b_eV), ("30 meV", 0.030), ("0,1 m_t", "x"), ("totale", "full")]
mpk = kg(mp_eV)
for name, eb in cases:
    if eb == "x":
        mt = mp_eV/1.9; eb = 0.1*mt
    elif eb == "full":
        mt = mp_eV; eb = mt
    else:
        mt = mt_of_eb(eb)
    a = a_scatt(mt, eb); add = 0.6*a
    kap = hbar**2*add/(G*mpk**3)
    s = [f"{name:9s}: a = {a*1e6:.3f} µm, a_dd = {add*1e6:.3f} µm, kappa_eq = hbar^2 a_dd/(G m_p^3) = {kap/kpc**2:.3g} kpc^2,",
         f"rayon de Thomas-Fermi pi sqrt(kappa) = {np.pi*np.sqrt(kap)/kpc:.0f} kpc ;"]
    for env, rho, sig in ENV[2:]:
        s.append(f"P_dd/(rho sig^2) [{env}] = {2*np.pi*G*kap*rho/sig**2:.2e}")
    p(" ".join(s))
p("Rappel v27 : kappa = 0,1 kpc^2 (cohésion des rotors) ; borne Lyman-alpha kappa_eq < 2e-9 kpc^2.")

p("\n=== (D) Brisure des paires ===")
for eb_name, eb in [("E0", E0_eV), ("30 meV", 0.03)]:
    for v in [10e3, 150e3, 1000e3, 4500e3]:
        Erel = 0.5*(mp_eV/2)*(v*np.sqrt(2))**2/c**2   # masse réduite m_p/2, v_rel = sqrt2 sigma
        p(f"eps_b = {eb_name}: sigma = {v/1e3:5.0f} km/s : E_rel = {Erel:.2e} eV, m_p sigma^2 = {mp_eV*(v/c)**2:.2e} eV, eps_b/E_rel = {eb/Erel:.2e}")
p("(4500 km/s : ordre de grandeur des vitesses de collision d'amas, de mémoire)")
p("Le gaz est dégénéré (n lambda_T^3 >> 1, Q1-F) : la fraction brisée à l'équilibre est ~ exp(-E_gap/kT), E_gap ~ eps_b/2.")
for env, rho, sig in ENV[2:]:
    kT = mp_eV*(sig/c)**2
    p(f"  {env:20s}: E0/(2 m sigma^2) = {E0_eV/(2*kT):.2e} -> fraction brisée ~ exp(-{E0_eV/(2*kT):.1e})")

p("\n=== (E) Liaison minimale : max(taille n a^3, thermique, collisions) ===")
for env, rho, sig in ENV[2:]:
    kF = kF_trios(rho)
    EF = (hbarc_eVm*kF)**2/(2*mt0)
    p(f"{env:20s}: 2E_F = {2*EF*1e3:.3g} meV (1/(kF a) = 1) ; 30 kT = {30*mp_eV*(sig/c)**2*1e3:.2e} meV ; collision {0.5*(mp_eV/2)*(2*sig**2)/c**2*1e3:.1e} meV")

open("v2_pauli_tg_out.txt", "w").write("\n".join(out) + "\n")
