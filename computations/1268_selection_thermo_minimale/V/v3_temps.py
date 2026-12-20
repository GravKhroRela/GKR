"""1268 / V / Q2-Q3 : chaleur de mise en place d'une charge nee froide et soutenue ; temps.
Lancer : python3 -I -B v3_temps.py > v3_temps_out.txt
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from lib1268 import *

Mb = 6.0e10; V = Vf(Mb)
print(f"Voie lactee : M_b = {Mb:.1e} Msun, V_f = {V:.1f} km/s, r_M = {G*Mb/V**2:.2f} kpc")

print("\n=== A. Chaleur de mise en place d'une charge soutenue nee froide (travail du vide, fonction d'etat) ===")
print("e_s = [E_0(uniforme, R_i) - E_0(loi)]/M_c, E_0 = (1/G) int_0^B [V(q) - g_b q] r^2 dr, B = 1 Mpc")
B = 1000.0


def E0_profile(qfun, Mc):
    f = lambda r: (Vpot(min(qfun(r), A0 * (1 - 1e-15))) - G * Mb / r ** 2 * qfun(r)) * r ** 2
    pts = [1e-2, 1.0, 10.0, 100.0]
    return quad(f, 1e-3, B, points=pts, limit=800, epsabs=0, epsrel=1e-10)[0] / G


for Rlaw in [150.0, 300.0, 600.0]:
    Mc = law_point(Mb, np.array([Rlaw]))[2][0]
    qlaw = lambda r: q_of_gN(G * Mb / r ** 2)[0] if r < Rlaw else G * Mc / r ** 2
    El = E0_profile(qlaw, Mc)
    for Ri in [Rlaw, 2 * Rlaw, B]:
        if Ri > B:
            continue
        qu = lambda r: G * Mc * r / Ri ** 3 if r < Ri else G * Mc / r ** 2
        Eu = E0_profile(qu, Mc)
        print(f" loi jusqu'a {Rlaw:4.0f} kpc (M_c={Mc:.2e}), charge initiale uniforme jusqu'a {Ri:5.0f} kpc : "
              f"e_s = {(Eu-El)/Mc/V**2:.3f} V_f^2")
print(" (a comparer a la chaleur de viriel d'une chute libre, 0,75 V_f^2)")

print("\n=== B. Collisions (contact, lambda = 1) ===")
for m in [1.0, 2.5, 3.0]:
    mk = m * EVKG
    kap = 0.1 * KPC ** 2
    a = G_SI * kap * mk ** 3 / HBAR_SI ** 2
    sig = 8 * np.pi * a ** 2
    sm = sig / mk
    print(f" m = {m} eV : a = {a:.3e} m ; sigma/m = {sm*10:.3e} cm^2/g")
    for r in [10.0, 100.0, 300.0]:
        rho = law_point(Mb, np.array([r]))[1][0] * MSUN_KPC3
        mfp = 1 / (rho * sm)
        v = V / np.sqrt(2) * 1e3
        print(f"    r = {r:4.0f} kpc : rho = {rho:.2e} kg/m^3, libre parcours = {mfp/1e3:.2e} km, "
              f"temps de collision = {mfp/v:.2e} s ; conduction r^2/(l v/3) = {(r*KPC)**2/(mfp*v/3)/GYR:.1e} Gyr")
print(" Rapport 3 eV / 1 eV de sigma/m : (3)^5 = 243 ; 2,5 eV : 2,5^5 = 97,7")

print("\n=== C. Separation thermique ===")
kap_kpc2 = 0.1
for r in [10.0, 20.0, 50.0, 100.0, 180.0, 300.0]:
    t = r ** 2 / (5 * V * np.sqrt(kap_kpc2)) / KPC_PER_KMS_GYR
    print(f" contre-courant sous c_s = V sqrt(kappa)/r : r = {r:5.0f} kpc -> t = {t:7.2f} Gyr")
for sfac in [1 / np.sqrt(2), 0.987]:
    for Bk in [700.0, 1000.0, 2000.0, 3800.0]:
        print(f" detente de la composante thermique soutenue jusqu'a B={Bk:.0f} kpc a s_T={sfac:.2f} V : "
              f"B/s_T = {Bk/(sfac*V)/KPC_PER_KMS_GYR:.1f} Gyr")

print("\n=== D. Goulot macroscopique t >= sqrt(2 r^3/G M_b) = 2/omega_par ===")
for Mbx in [6.0e10, 6.24e10, 8e10]:
    for tG in [10.0, 13.8]:
        t = tG * KPC_PER_KMS_GYR   # kpc/(km/s)
        r1 = (G * Mbx * t ** 2 / 2) ** (1 / 3)
        r2 = (2 * G * Mbx * (t / (2 * np.pi)) ** 2) ** (1 / 3)
        print(f" M_b={Mbx:.2e}, t={tG:4.1f} Gyr : r(2/omega)={r1:5.0f} kpc ; r(2pi/omega)={r2:5.0f} kpc")
for Mbx in [1e9, 1e10, 1e11]:
    t = 13.8 * KPC_PER_KMS_GYR
    print(f" M_b={Mbx:.0e} : r(2/omega, 13,8 Gyr) = {(G*Mbx*t**2/2)**(1/3):5.0f} kpc")

print("\n=== E. Lecture S, modele uniforme : composante thermique saturee remplissant B, condensat = reste ===")
print("chaleur e M_ch = 0,5 (zeta52/zeta32)... : (3/2)(zeta52/zeta32) s_T^2 M_sat(s_T) = e M_ch V^2 ; M_sat = (4pi/3) B^3 rho_sat(s_T)")
for m in [2.5, 3.0]:
    for Bk in [1000.0, 2000.0]:
        for fav in [0.5, 1.0]:
            Mch = fav * V ** 2 * Bk / G
            for e in [0.1, 0.3, 0.75]:
                f = lambda s: 1.5 * ZETA52 / ZETA32 * s ** 2 * 4 * np.pi / 3 * Bk ** 3 * rho_sat(s, m) - e * Mch * V ** 2
                s = brentq(f, 1e-3, 1e4)
                Msat = 4 * np.pi / 3 * Bk ** 3 * rho_sat(s, m)
                fn = Msat / Mch
                rf = r_frontier(Mb, m, s) if fn < 1 else 0
                print(f" m={m} B={Bk:.0f} f_av={fav} e={e:4.2f} : s_T={s:6.1f} km/s, f_thermique={fn:5.2f}, "
                      f"{'r_f=%.0f kpc' % rf if fn < 1 else 'pas de condensat'}")
