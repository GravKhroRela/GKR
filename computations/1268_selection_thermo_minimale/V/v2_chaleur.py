"""1268 / V / Q2 : budget de chaleur, fraction normale, frontiere de coherence a 2,5 et 3 eV.
Lancer : python3 -I -B v2_chaleur.py > v2_chaleur_out.txt

Fermetures thermiques :
 F1 : s_T = V_f/sqrt2 (isotherme virialise ; = chaleur 0,75 V^2 portee par un gaz non degenere)
 F2 : chaleur e V^2 par unite de masse gardee dans r_f par la normale saturee (f_n = 1/3) :
      s_T^2 = e V^2 / (0.5 * zeta52/zeta32) ; e = 0,75 -> s_T = 1,709 V
 F3 : chaleur 0,75 V^2 gardee dans le domaine critique par un gaz sature : s_T^2 = 0,75/(1.5*zeta52/zeta32) V^2
Lecture S (vide critique soutenant toute la charge jusqu'a B) : la composante thermique n'est liee
que par les baryons ; elle remplit le domaine presque uniformement ; il faut un inventaire
M_ch >= M_sat(B) = (4pi/3) B^3 rho_sat(s_T) pour qu'un condensat existe.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import quad
from lib1268 import *

masses = [2.5, 3.0]
Mbs = [1e9, 1e10, 6e10, 1e11, 1e12]
fac_F2 = np.sqrt(1 / (0.5 * ZETA52 / ZETA32) * 0.75)
fac_F3 = np.sqrt(0.75 / (1.5 * ZETA52 / ZETA32))
print(f"Facteurs s_T/V_f : F1 = {1/np.sqrt(2):.3f} ; F2 = {fac_F2:.3f} ; F3 = {fac_F3:.3f}")
print("Controle 1265 (F1, 3 eV, Mb=1e9..1e12 : 0,30-0,94 Mpc ; 2,5 eV : 0,43-1,35 Mpc)")

print("\n=== r_f (kpc) ===")
print("m(eV) ferm.  " + "  ".join(f"Mb={x:.0e}" for x in Mbs))
RF = {}
for m in masses:
    for lab, fac in [("F1", 1 / np.sqrt(2)), ("F3", fac_F3), ("F2", fac_F2)]:
        row = []
        for Mb in Mbs:
            rf = r_frontier(Mb, m, fac * Vf(Mb))
            RF[(m, lab, Mb)] = rf
            row.append(f"{rf:9.0f}")
        print(f"{m:4.1f}  {lab}   " + "  ".join(row))
print("V_f (km/s) : " + ", ".join(f"{Vf(x):.0f}" for x in Mbs))

print("\n=== Fraction normale dans r_f (profil de la loi, baryons ponctuels) ===")
for m in masses:
    for Mb in [1e10, 1e11]:
        rf = RF[(m, "F1", Mb)]
        q, rho, Mc, Vc = law_point(Mb, np.array([rf]))
        Mn = 4 * np.pi / 3 * rf ** 3 * rho[0]
        print(f" m={m} eV, Mb={Mb:.0e} : r_f={rf:.0f} kpc, M_n/M_c(<r_f) = {Mn/Mc[0]:.4f} (1/3 en r^-2)")

print("\n=== Lecture S : liaison de la composante thermique soutenue au-dela de r_f ===")
for m in masses:
    for Mb in [1e10, 1e11]:
        V = Vf(Mb); rf = RF[(m, "F1", Mb)]; sT = V / np.sqrt(2)
        for B in [700.0, 1000.0, 2000.0, 3800.0]:
            if B <= rf:
                continue
            dphib = G * Mb * (1 / rf - 1 / B)
            print(f" m={m}, Mb={Mb:.0e}, r_f={rf:.0f}, B={B:.0f} : z(B)/z(r_f) >= exp(-{dphib/sT**2:.3f}) = {np.exp(-dphib/sT**2):.3f}")

print("\n=== Lecture S : inventaire requis pour qu'un condensat existe, f_req = M_sat(B)/(V_f^2 B/G) ===")
print("(f_req > ~1 : la charge de la loi jusqu'a B ne suffit pas ; pas de condensat, pas de loi)")
for m in masses:
    for lab, fac in [("F1", 1 / np.sqrt(2)), ("F3", fac_F3)]:
        for Mb in [1e9, 1e10, 1e11]:
            V = Vf(Mb)
            rs = rho_sat(fac * V, m)
            row = []
            for B in [700.0, 1000.0, 2000.0, 3800.0]:
                Msat = 4 * np.pi / 3 * B ** 3 * rs
                row.append(f"B={B:.0f}:{Msat/(V**2*B/G):6.2f}")
            print(f" m={m} {lab} Mb={Mb:.0e} : " + "  ".join(row))

print("\n=== Ou va la chaleur : capacites (par unite de masse de charge) ===")
print(f" gaz non degenere : (3/2) s_T^2 ; s_T = V/sqrt2 -> {0.75:.3f} V^2 (= chaleur de viriel)")
print(f" normale saturee dans r_f (f_n = 1/3) : (1/3)(3/2)(zeta52/zeta32) s_T^2 = {0.5*ZETA52/ZETA32*0.5:.4f} V^2 pour s_T=V/sqrt2")
print(f" chaleur a sortir du coeur si e=0,75 V^2 et temperature commune s_T=V/sqrt2 : {0.75-0.5*ZETA52/ZETA32*0.5:.3f} V^2 par unite de masse du coeur")

print("\n=== Lecture N/liaison eps_b : cout en masse d'une evaporation propre, e/eps_b ===")
for eps in [5, 7, 10, 14]:
    print(f" eps_b = {eps} V^2 : chaleur 0,75 V^2 -> masse emportee >= {0.75/eps:.3f} (borne basse, quanta au ras du seuil)")
