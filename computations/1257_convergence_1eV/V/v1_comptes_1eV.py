"""
1257 / V -- Q1 : refaire les comptes de 1111 a mc^2 = 1 eV (et grille de m pour comparaison).
Lancer : python3 -I -B v1_comptes_1eV.py > v1_comptes_1eV_out.txt
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib1257 import *

MS = [6e-3, 1.2e-2, 1.5e-2, 0.1, 0.3, 1.0, 1.8, 3.4]
GALS = [galaxy("Voie lactee V=175, r_ex=180, R_w=440", 175e3, 180, 440),
        galaxy("Voie lactee V=175, r_ex=360 (inventaire double), R_w=440", 175e3, 360, 440),
        galaxy("naine V=50, r_ex=100, R_w=240", 50e3, 100, 240)]

print("=== A. Contact v27 (a = G kappa m^3/hbar^2, sigma = 8 pi a^2), kappa = 0.1 kpc^2, lambda = 1")
print(" m(eV) | a (m)     | sigma/m (cm2/g) | k a (v=500 km/s) | ratio a/borne 1e-25 m")
for m in MS:
    a = a_contact(m); k = mass(m) * 5e5 / hbar
    print(f" {m:6.3g} | {a:9.2e} | {cm2g(sig_m(m)):15.3e} | {k*a:16.2e} | {a/1e-25:9.2e}")
print(" Contact lambda^3 : nul en phase non polarisable (fond) -> la foret Lyman-alpha ne le borne pas.")
kap_eq = 2e-9 * kpc**2
for m in (1e-2, 1.0):
    print(f" auto-interaction lambda_4 a la borne Lyman-alpha kappa_eq=2e-9 kpc^2, m={m} eV : a={a_contact(m,kap_eq):.2e} m, "
          f"sigma/m={cm2g(sig_m(m,kap_eq)):.2e} cm2/g")

print("\n=== B. Degenerescence et collisions dans la charge froide a la loi (V=175 km/s), m = 1 eV")
V = 175e3; m = 1.0; M = mass(m)
for r_kpc in (10, 50, 180, 300):
    rho = rho_law(V, r_kpc * kpc); n = rho / M
    sig = sigma_contact(m)
    s = V / np.sqrt(2)
    D = rho * lam_T(m, M * s**2)**3 / M
    f_occ = 6 * np.pi**2 * n * (hbar / (M * V))**3
    G0 = n * sig * V
    print(f" r={r_kpc:4d} kpc: rho={rho/(Msun/kpc**3):.2e} Msun/kpc3, D=rho lamT^3/m (sigma=V/sqrt2)={D:.2e}, "
          f"gain de Bose f={f_occ:.1e}, 1/(n s v)={1/G0:.2e} s, tau_kin={1/(G0*f_occ):.2e} s, "
          f"lpm(quanta chauds)={1/(n*sig)/kpc:.2e} kpc")

print("\n=== C. Equilibre ferme : toute la chaleur dans la composante normale saturee (NR, mu=0)")
print("     boite 'coeur' : normale confinee a r<r_ex ; boite 'dom' : normale uniforme jusqu'a la paroi R_w")
for gx in GALS:
    V = gx["V"]; Mc = gx["Mc"]; r_ex = gx["r_ex"]; R_w = gx["R_w"]
    eps_b = sst**2 + V**2
    cases = {"herite 0.75V2": 0.75 * V**2, "1110 0.7s*2": 0.7 * sst**2, "paroi s*2+0.75V2": sst**2 + 0.75 * V**2}
    print(f"\n### {gx['name']} : M_b={gx['Mb']/Msun:.2e}, M_c={Mc/Msun:.2e} Msun, eps_b=({np.sqrt(eps_b)/1e3:.0f} km/s)^2")
    print("  m(eV)| boite | chaleur          | sqrt(kT/m) km/s | kT/mc2  | f_n   | eta=eps_b m/kT | rho_n/rho_ph(r_ex) | P_n/Pi0 | "
          "t_fuite diff.(Gyr) | t_vent (Gyr) | f_ev = e/(eps_b+1.284kT0/m) - e/eps_b")
    for m in MS:
        M = mass(m)
        r1 = sig_m(m) * V**2 / (4 * np.pi * G)
        for box, Rb in (("coeur", r_ex), ("dom", R_w)):
            Vb = 4 / 3 * np.pi * Rb**3
            for k, e in cases.items():
                kT = kT_from_u(m, e * Mc / Vb)
                fn = M * nT(m, kT) * Vb / Mc
                v2 = kT / M
                eta = eps_b / v2
                vbar = np.sqrt(8 * v2 / np.pi)
                t_leak = 0.6 * r1 / vbar / Gyr
                t_wind = Rb * np.exp(min(eta, 700)) / (3 * np.sqrt(v2)) / Gyr
                rr = M * nT(m, kT) / rho_law(V, r_ex)
                P = PT(m, kT) / Pi0
                fev_lo = e / (eps_b + 1.284 * v2); fev_hi = e / eps_b   # enthalpie du gaz normal sature : (5/3)(3/2)(z52/z32) kT/m = 1.284 kT/m
                flag = "" if fn <= 1 else "  [f_n>1 : pas de condensat]"
                print(f"  {m:5.3g}| {box:5s} | {k:16s} | {np.sqrt(v2)/1e3:15.0f} | {kT/(M*c**2):7.1e} | {fn:5.2g} | {eta:14.2f} | "
                      f"{rr:18.2g} | {P:7.2g} | {t_leak:18.2e} | {t_wind:12.2g} | {min(fev_lo,1):.2f}-{min(fev_hi,1):.2f}{flag}")

print("\n=== D. Lois d'echelle (a densite et chaleur fixees) : kT/m ~ m^-8/5, f_n ~ m^8/5, t_fuite ~ sigma/m / v ~ m^5.8")
gx = GALS[0]; V = gx["V"]; e = 0.75 * V**2; Vb = 4 / 3 * np.pi * gx["r_ex"]**3
ms = np.array([1e-2, 1.0])
fn = []; vv = []; tl = []
for m in ms:
    kT = kT_from_u(m, e * gx["Mc"] / Vb); M = mass(m)
    fn.append(M * nT(m, kT) * Vb / gx["Mc"]); vv.append(kT / M)
    tl.append(0.6 * sig_m(m) * V**2 / (4 * np.pi * G) / np.sqrt(8 * kT / M / np.pi))
print(f" pentes 1e-2 -> 1 eV : d ln f_n/d ln m = {np.log(fn[1]/fn[0])/np.log(100):.3f} ; d ln(kT/m) = {np.log(vv[1]/vv[0])/np.log(100):.3f} ; "
      f"d ln t_fuite = {np.log(tl[1]/tl[0])/np.log(100):.3f}")

print("\n=== E. Goulot macroscopique (independant de m) : t >= sqrt(2 r^3/G M_b) ; periode 2 pi/omega_par, omega_par^2 = 2 G M_b/r^3")
for Mb_sun in (6.24e10, 8e10):
    Mb = Mb_sun * Msun
    for t in (10 * Gyr, 13.8 * Gyr):
        r1_ = (G * Mb * t**2 / 2)**(1 / 3) / kpc
        r2_ = (2 * G * Mb * (t / (2 * np.pi))**2)**(1 / 3) / kpc
        print(f" M_b={Mb_sun:.2e} Msun, t={t/Gyr:4.1f} Gyr : r(2/omega)={r1_:5.0f} kpc ; r(periode)={r2_:5.0f} kpc")

print("\n=== F. Opacite au flux de chaleur reinjecte (barres) : a_P/g ~ m^5, 0.03 a 1e-2 eV (v27)")
for m in (1e-2, 0.1, 1.0):
    print(f" m={m} eV : a_P/g ~ {0.03*(m/1e-2)**5:.1e}")

print("\n=== G. Coquille de condensat dans la marche (1111 T4-C) : M_coq/M >~ 2 (e/s*^2)(delta/R_w), delta/R ~ 4.4 V_inf/V")
for e_name, e in (("herite", 0.75 * 175e3**2), ("paroi", sst**2 + 0.75 * 175e3**2)):
    for dR in (0.05, 0.1, 0.3):
        print(f" {e_name}: delta/R_w={dR} -> M_coq/M >~ {2*e/sst**2*dR:.2f}")
