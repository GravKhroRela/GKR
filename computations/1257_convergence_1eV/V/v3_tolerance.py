"""
1257 / V -- Q3 : temperature residuelle que la loi tolere, et si elle est atteinte a 1 eV.
Lancer : python3 -I -B v3_tolerance.py > v3_tolerance_out.txt
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib1257 import *

m = 1.0; M = mass(m)
cases = [("Voie lactee", 175e3, 180, 440, (30, 100, 180, 300)),
         ("Voie lactee inv. double", 175e3, 360, 440, (30, 100, 180, 300)),
         ("naine", 50e3, 100, 240, (10, 30, 100))]
for name, V, rex_k, Rw_k, radii in cases:
    gx = galaxy(name, V, rex_k, Rw_k); Mb = gx["Mb"]; r_ex = gx["r_ex"]; Mc = gx["Mc"]
    Vb = 4 / 3 * np.pi * r_ex**3
    print(f"\n### {name} : V={V/1e3:.0f} km/s, M_b={Mb/Msun:.2e}, r_ex={rex_k} kpc, M_c={Mc/Msun:.2e}")
    # 1. viriel sans coquille de paroi : e <= (G M_b / 2 r_ex) ln(r_ex/r_in)
    for r_in_k in (1, 10):
        e_vir = G * Mb / (2 * r_ex) * np.log(rex_k / r_in_k)
        print(f"  viriel (baryons seuls, r_in={r_in_k} kpc) : e <= {e_vir/V**2:.3f} V^2 = ({np.sqrt(e_vir)/1e3:.0f} km/s)^2")
    # 2. SPARC tau < 0.03 (charge chaude classique) : e = 0.75 tau V^2
    print(f"  SPARC tau<0.03 (classique) : e <= {0.75*0.03:.4f} V^2, sigma_p < {np.sqrt(0.03/2):.3f} V_c")
    # 3. degenerescence : rho_n = m n_T(T) <= rho_ph(r)
    for r_k in radii:
        rho = rho_law(V, r_k * kpc)
        kTm = kT_max_degenerate(m, rho) / M
        print(f"  degenerescence a r={r_k:3d} kpc (rho_ph={rho/(Msun/kpc**3):.2e} Msun/kpc3) : sqrt(kT_max/m)={np.sqrt(kTm)/1e3:.0f} km/s "
              f"= {np.sqrt(kTm)/V:.2f} V ; m_max(sigma=V/sqrt2) = {(kTm/(V**2/2))**(3/8):.2f} eV")
    # 4. temperature et fraction normale pour une chaleur residuelle e (boite coeur), a 1 eV
    eps_b = sst**2 + V**2
    for e_name, e in (("tol. SPARC 0.0225 V2", 0.0225 * V**2), ("tol. viriel 0.07 V2", 0.07 * V**2),
                      ("herite 0.75 V2", 0.75 * V**2), ("paroi s*2+0.75V2", sst**2 + 0.75 * V**2)):
        kT = kT_from_u(m, e * Mc / Vb); fn = M * nT(m, kT) * Vb / Mc
        rr = M * nT(m, kT) / rho_law(V, 300 * kpc)
        print(f"   e={e_name:22s}: sqrt(kT/m)={np.sqrt(kT/M)/1e3:4.0f} km/s, f_n={fn:.3f}, rho_n/rho_ph(300 kpc)={rr:.2f}, "
              f"eta={eps_b*M/kT:.2f}, P_n/Pi0={PT(m,kT)/Pi0:.2f}")
    # 5. chaleur a evacuer pour atteindre la tolerance, et cout en masse a 1 eV (sortie hydrodynamique)
    for e0n, e0 in (("herite", 0.75 * V**2), ("paroi", sst**2 + 0.75 * V**2)):
        for et, h_fac in ((0.0225 * V**2, 1.284), (0.07 * V**2, 1.284), (0.07 * V**2, 2.0)):
            # integration : dE = -(eps_b + 2.5 kT/m) dM, E = e M, T fixe par (E, M) dans la boite
            Mcur = Mc; E = e0 * Mc; lost = 0.0
            while E / Mcur > et:
                kT = kT_from_u(m, E / Vb); dM = 1e-4 * Mcur
                E -= (eps_b + h_fac * kT / M) * dM; Mcur -= dM
            print(f"   {e0n} -> tolerance {et/V**2:.4f} V^2 : masse perdue {1-Mcur/Mc:.3f} (normale seule, enthalpie emportee eps_b + {h_fac} kT/m) ; melange (condensat entraine) : jusqu'a {min((e0-et)/eps_b,1):.2f}")

print("\n### Piste paroi [I] : pression d'un gaz normal sature retenu dans le domaine (R_w = 440 kpc)")
for P_target in (1.3, 1.5):
    for eta in (1, 3, 5):
        v2 = (sst**2 + 175e3**2) / eta
        # P = zeta52 kT / lam_T^3 = zeta52 (m v2) (m^2 v2/(2 pi hbar^2))^{3/2}  ~ m^4
        P1 = PT(1.0, mass(1.0) * v2)
        mneed = (P_target * Pi0 / P1)**0.25
        Vb = 4 / 3 * np.pi * (440 * kpc)**3
        e_need = 1.5 * P_target * Pi0 * Vb / (175e3**2 * 180 * kpc / G)
        print(f"  P_n={P_target} Pi0, eta={eta}: sqrt(kT/m)={np.sqrt(v2)/1e3:.0f} km/s -> m={mneed:.2f} eV ; chaleur requise "
              f"e={e_need/175e3**2:.2f} V^2 par unite de charge (r_ex=180)")
