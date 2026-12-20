"""1268 / V / Q4 : couches du vide a temperature finie.
Lancer : python3 -I -B v4_couches.py > v4_couches_out.txt

D_Theta(y) = 3y int_0^{1/3} (Delta/s) tanh(Delta s/Theta) dDelta, s = sqrt(y^2+Delta^2)
q/a0 = 6 D_Theta(y), g_b/a0 = 12 (y - D_Theta(y)) (pleine activite, sans cohesion).
Theta_99(g_b) : racine de 6 D_Theta(y_*) = 0,99 q0/a0, y_* = (g_b/a0 + 2 w_*)/12, w_* = 0,99 q0/a0.
Condition sur l'echelle des couches : E_c >= m s_T^2/Theta_99 ; si E_c = eps mc^2 : s_T <= c sqrt(eps Theta_99).
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from lib1268 import *


def D0(y):
    return y * (np.sqrt(1 + 9 * y * y) - 3 * y)


def DT(y, Th):
    if Th == 0:
        return D0(y)
    # D0 - DT = 3y int (Delta/s)(1 - tanh(Delta s/Th)) : integrand concentre a Delta s <~ Th
    f = lambda d: (d / np.sqrt(y * y + d * d)) * (1 - np.tanh(d * np.sqrt(y * y + d * d) / Th))
    dmax = min(1 / 3, 40 * Th / max(y, np.sqrt(Th)) + 40 * np.sqrt(Th))
    pts = [x for x in [Th / max(y, 1e-30), np.sqrt(Th)] if x < dmax]
    I = quad(f, 0, dmax, points=pts or None, limit=400, epsabs=0, epsrel=1e-12)[0]
    return D0(y) - 3 * y * I


def q0_of_gb(gb):            # gb, q en unites de a0, froid : g_b = 12 (y - D0), q = 6 D0
    y = brentq(lambda y: 12 * (y - D0(y)) - gb, 1e-14, 10, xtol=1e-18, rtol=1e-15)
    return 6 * D0(y)


def theta99(gb):
    q0 = q0_of_gb(gb)
    w = 0.99 * q0
    ys = (gb + 2 * w) / 12
    f = lambda lt: np.log(6 * DT(ys, np.exp(lt)) / w)
    return np.exp(brentq(f, np.log(1e-14), np.log(1e-1), xtol=1e-12)), q0


if __name__ == "__main__":
    th, q0 = theta99(4e-5)
    print(f"Controle : g_b/a0 = 4e-5 : q0/a0 = {q0:.12f} (note : 0,006309565215) ; Theta_99 = {th:.8e} (note : 2,62455166e-7)")
    print(f"Vitesse limite si E_c = m c^2 : s_T <= c sqrt(Theta_99) = {C_KMS*np.sqrt(th):.1f} km/s")
    print(f"Controle : s_T = 200 km/s, mc^2 = 1 eV : E_c >= {1.0*(200/C_KMS)**2/th:.3f} eV (note : 1,696)")

    print("\n=== Theta_99 et vitesse limite c sqrt(eps Theta_99) en fonction de g_b ===")
    for gb in [4e-5, 1e-4, 1e-3, 1e-2, 1e-1]:
        t, _ = theta99(gb)
        print(f" g_b/a0 = {gb:7.1e} : Theta_99 = {t:.3e} ; s_max(eps=1) = {C_KMS*np.sqrt(t):7.1f} km/s")

    print("\n=== Au bord de coherence r_f (F1, s_T = V/sqrt2), E_c requis en unites de mc^2 ===")
    for m in [2.5, 3.0]:
        for Mb in [1e9, 1e10, 6e10, 1e11, 1e12]:
            V = Vf(Mb); sT = V / np.sqrt(2)
            rf = r_frontier(Mb, m, sT)
            gb = G * Mb / rf ** 2 / A0
            t, _ = theta99(gb)
            print(f" m={m} Mb={Mb:.0e} : r_f={rf:5.0f} kpc, g_b/a0={gb:.2e}, Theta_99={t:.2e}, "
                  f"E_c/mc^2 >= {(sT/C_KMS)**2/t:.3f} ; au test profond (4e-5) : {(sT/C_KMS)**2/th:.3f}")

    print("\n=== Reponse a eps = E_c/mc^2 = 1 au test profond pour les vitesses de la fenetre ===")
    y_of = lambda gb, Th: brentq(lambda y: 12 * (y - DT(y, Th)) - gb, 1e-12, 10, xtol=1e-16)
    for sT in [50.0, 100.0, 141.0, 154.0, 200.0, 250.0]:
        Th = (sT / C_KMS) ** 2
        y = y_of(4e-5, Th)
        print(f" s_T = {sT:5.0f} km/s : Theta = {Th:.2e}, q_Theta/q_0 = {6*DT(y,Th)/q0:.4f}")
