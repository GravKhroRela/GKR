"""1264 - V. v3 : echappatoires (ordres de grandeur).
1. reservoir baryonique ; 2. ejection / charge restee hors du domaine (moment des j les plus grands) ;
3. composante normale qui s'evade (1257) ; 4. rayon lagrangien de la charge (d'ou vient-elle ?) ;
5. tourbillons : Omega_inh / seuil de surface (mise a l'echelle de 1262) ; 6. ellipsoide irrotationnel.
"""
import numpy as np
from lib1264 import *

Iz = Iz_profile()
Jstar = 4.7281e-19 * Iz
Jinh = jbar(0.035) * MC
print(f'J_inh(0,035) = {Jinh/Jstar:.2f} J*')

# 1. baryons
print(f'1. baryons (meme j moyen) : J_b = {MB/MC*100:.1f} % de J_inh ; pour absorber 65-80 % de J_inh, '
      f'j_b devrait croitre d\'un facteur {0.65*MC/MB:.0f}-{0.80*MC/MB:.0f}')

# 2. ejection des plus grands j (profil de Bullock, mu = 1,06 / 1,25 / 2) : fraction de masse a perdre
#    pour que le moment restant tombe a lambda'_tol/0,035 du total (lambda'_tol = 0,012 et 0,02)
for mu in (1.06, 1.25, 2.0):
    f = np.linspace(0, 1, 200001)
    j = bullock_jofm(f, mu, 1.0)          # j / jbar
    Jc = np.concatenate([[0], np.cumsum(0.5 * (j[1:] + j[:-1]) * np.diff(f))])
    out = []
    for lt in (0.012, 0.02):
        # on garde une fraction de masse fk (plus petits j) ; moment specifique moyen garde / jbar = Jc(fk)/fk ;
        # condition : J_garde = Jc(fk) <= (lt/0,035) * fk  ->  moment specifique du reste compatible avec lt
        ok = Jc[1:] <= (lt / 0.035) * f[1:]
        fk = f[1:][ok].max() if ok.any() else 0
        out.append(f"lambda'_tol={lt}: masse gardee {fk*100:.0f} % (perte {100-fk*100:.0f} %)")
    print(f'2. ejection des grands j, Bullock mu={mu} : ' + ' ; '.join(out))

# 3. normale qui s'evade (1257 : 8-15 % de la charge a 1 eV), j moyen
print('3. normale de 1257 (8-15 % de la masse, j moyen) : emporte 8-15 % de J_inh ; il faudrait 65-80 %')

# 4. rayon lagrangien
rho_m = OM_M * RHOC
Mt = MC * (1 + 0.049 / 0.266)   # charge + part baryonique cosmique associee (ordre de grandeur)
RL = (3 * Mt / (4 * np.pi * rho_m))**(1 / 3)
print(f'4. rayon lagrangien comobile de la charge (+ baryons cosmiques) : {RL/(1e3*KPC):.2f} Mpc ; nuage du sec. 8 : 0,5 Mpc ;'
      f' compression du nuage de 500 kpc a ~170 kpc : facteur {500/172.5:.1f}')

# 5. tourbillons : seuil de surface (1262 : Omega_note/Omega_s = 0,02-0,07 a 172,5 kpc)
fac = Jinh / Jstar
print(f'5. Omega_inh/Omega_s ~ {0.02*fac:.2f}-{0.07*fac:.2f} (mise a l\'echelle de 1262, [Ca]) ; '
      f'n_v = m Omega/(pi hbar) = {1*EV/C**2*(Jinh/Iz)/(np.pi*HBAR):.2e} m^-2 ; N_v ~ {1*EV/C**2*(Jinh/Iz)*R_EDGE**2/HBAR:.2e}')

# 6. ellipsoide irrotationnel (Riemann S irrotationnel) : J_irr/J_rigide = ((a^2-b^2)/(a^2+b^2))^2 a Omega de figure fixe
for e in (0.1, 0.3, 0.5):
    print(f'6. a/b = {1+e:.1f} : ((a^2-b^2)/(a^2+b^2))^2 = {((((1+e)**2-1)/((1+e)**2+1))**2):.3f} '
          f'-> Omega_figure / Omega_rigide = {1/((((1+e)**2-1)/((1+e)**2+1))**2):.0f} pour le meme J')

# 7. temps : periode de rotation heritee
Om = Jinh / Iz
print(f'7. Omega_inh = {Om:.3e} s^-1 ; periode {2*np.pi/Om/GYR:.1f} Gyr ; Omega_inh t_H = {Om*13.8*GYR:.2f}')
# comparaison a la rotation de la note
print(f'   Omega_inh / Omega_note = {Om/4.7281e-19:.2f}')
