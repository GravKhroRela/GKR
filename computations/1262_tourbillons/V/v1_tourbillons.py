"""Dossier 1262 - V. Tourbillons dans la charge (analogue 3He-B en rotation).
Lecture seule du profil D froid de 1255 (dossier_1255/V/prof_D.npz) et de lib1255.
Toutes les grandeurs en SI sauf mention.
"""
import sys
import numpy as np
sys.path.insert(0, '/home/claude/gkr/dossier_1255/V')
import lib1255 as L

G, c, hbar, KPC, MYR, MSUN = L.G, L.C_LIGHT, L.HBAR, L.KPC, L.MYR, L.MSUN
GYR = 1e3 * MYR
U = L.Units(1.0)
cas = L.CASES['D']
a, zeta = cas['a'], cas['zeta']

# ---------- profil D froid ----------
d = np.load('/home/claude/gkr/dossier_1255/V/prof_D.npz')
x, u, Mred = d['x'], d['u'], d['M']
r = x * U.L
Mfac = U.L**2 * L.A0 / G
M = Mred * Mfac                      # masse cumulee (kg)
dM = np.diff(M)
rc = 0.5 * (r[1:] + r[:-1])
lam = L.lam_of_u(u)[0]
lamc = 0.5 * (lam[1:] + lam[:-1])
h = cas['h'](lamc)
f = lambda l: a * l + (1 - a) * l**2
Mc = M[-1]
Mh = np.sum(h * dM)
Iz = (2 / 3) * np.sum(rc**2 * dM)
# V_f = int f dV (noeuds, volumes duaux)
vol = 4 / 3 * np.pi * r**3
dvol = np.diff(vol)
Vf = np.sum(0.5 * (f(lam[1:]) + f(lam[:-1])) * dvol)
chi = 4 * U.Ku / (np.pi**2 * a * c**2)
eta = 2 * L.SIGS**2 * U.tc * np.sqrt(zeta / a)
Jst = eta * Mh
Ith = chi * Vf
Om = Jst / Iz
om = Jst / Ith
Eth = 0.5 * Jst**2 / Ith
Eorb = 0.5 * Jst**2 / Iz
# bord materiel
Rc = rc[np.where(dM > 1e-12 * Mc)[0][-1]]
print('=== Recontrole des chiffres de la note (sec. 36, 55, 56) ===')
print(f'M_c = {Mc:.4e} kg ; M_h/M_c = {Mh/Mc:.5f} ; R_c (dernier dM>0) = {Rc/KPC:.2f} kpc')
print(f'J* = {Jst:.4e} J s ; I_theta = {Ith:.4e} ; I_z = {Iz:.4e} kg m^2')
print(f'|omega_D| = {om:.4e} s^-1 ; Omega = {Om:.4e} s^-1')
print(f'E_theta = {Eth:.4e} J ; E_orb,min = {Eorb:.4e} J')
print(f'(I_th/(I_th+I_z))^2 = {(Ith/(Ith+Iz))**2:.3e}')
m = 1.0 * L.EV / c**2
print(f'm (1 eV) = {m:.4e} kg ; hbar/m = {hbar/m:.3f} m^2/s')
print(f'|eta| m/hbar = {eta*m/hbar:.4e}   (note : 5,379e22)')
v_edge = Om * 172.5 * KPC
print(f'v_rot(172.5 kpc) = {v_edge/1e3:.3f} km/s')
Vflat = (G * L.MB * L.A0)**0.25
print(f'V_f = (G M_b a0)^1/4 = {Vflat/1e3:.1f} km/s')

print('\n=== Q2 : densite de tourbillons (Feynman n_v = 2 Omega / kappa) ===')
kap_b = 2 * np.pi * hbar / m          # boson de masse m (v27 l.358 : h/m)
kap_p = np.pi * hbar / m              # quantum h/(2m) (paires de fermions de masse m, cas 3He)
nv = 2 * Om / kap_b
print(f'kappa = h/m = {kap_b:.2f} m^2/s ; n_v = m Omega/(pi hbar) = {nv:.4e} m^-2')
print(f'formule du protocole 2 m Omega/(pi hbar) = {2*nv:.4e} m^-2 : facteur 2 (vaut pour kappa = h/2m)')
b = nv**-0.5
print(f'distance entre tourbillons b = {b:.3e} m = {b/1.496e11:.3f} ua')
Nv_disk = nv * np.pi * (172.5 * KPC)**2
print(f'N_v (disque equatorial R_c=172,5 kpc) = {Nv_disk:.4e}  (note sec. 55 : 2,26e23)')
print(f'eta / (hbar/m) = {eta/(hbar/m):.4e} ; eta = {eta:.4e} m^2/s')
Gam = 2 * np.pi * 172.5 * KPC * v_edge
print(f'circulation au bord Gamma = {Gam:.4e} m^2/s = {Gam/kap_b:.4e} quanta ; eta/Gamma = {eta/Gam:.3f}')
LQM = hbar * Mc / m
print(f'J*/L_QM (L_QM = hbar M/m, Rindler-Daller & Shapiro) = {Jst/LQM:.4e}')

# densite locale de la charge, vitesse du son, longueur de cicatrisation
rho = dM / (4 * np.pi * rc**2 * np.diff(r))
iin = rc < 172.0 * KPC
Vloc = Vflat
sqk = np.sqrt(L.KAPPA_KPC2) * KPC
cs_coh = Vloc * sqk / rc                               # 1257 : c_s = V sqrt(kappa)/r
n_num = rho / m
a_s = 3.24e-12                                         # 1257 (contact)
cs_con = (hbar / m) * np.sqrt(4 * np.pi * n_num * a_s)
xi_coh = hbar / (np.sqrt(2) * m * cs_coh)
xi_con = hbar / (np.sqrt(2) * m * np.maximum(cs_con, 1e-30))
for rk in (20, 50, 100, 150, 170):
    i = np.argmin(abs(rc / KPC - rk))
    print(f'r={rk:4d} kpc rho={rho[i]:.3e} kg/m3  c_s(coh)={cs_coh[i]:.1f} m/s  xi(coh)={xi_coh[i]:.3e} m'
          f'  c_s(contact)={cs_con[i]:.2f} m/s  xi(contact)={xi_con[i]:.3e} m  Omega r={Om*rc[i]:.1f} m/s')
r_cross = np.sqrt(Vloc * sqk / Om)
print(f'Omega r = c_s(coh) a r = {r_cross/KPC:.1f} kpc (au-dela, rotation supercritique au sens de Landau)')

print('\n=== Q3 : cout du reseau ===')
lnb = np.log(b / xi_coh[iin])
E_lines = np.sum((hbar / m) * Om * lnb * dM[iin])       # int n_v * rho kappa^2/(4pi) ln dV
print(f'ln(b/xi) = {lnb.min():.1f}..{lnb.max():.1f} ; energie des lignes = {E_lines:.3e} J ;'
      f' / E_orb,min = {E_lines/Eorb:.2e}')
print(f'controle analytique 4 ln/N_v ~ {4*np.median(lnb)/Nv_disk:.2e}')
Om_c1 = (hbar / (m * (172.5 * KPC)**2)) * np.log(172.5 * KPC / np.median(xi_coh[iin]))
print(f'Omega_c1 (thermodynamique) = {Om_c1:.3e} s^-1 ; Omega/Omega_c1 = {Om/Om_c1:.2e}')
for rk in (100, 172.5):
    rr = rk * KPC
    om_par = np.sqrt(2 * G * L.MB / rr**3)
    om_circ = Vflat / rr
    print(f'r={rk} kpc : omega_par = {om_par:.3e}, V/r = {om_circ:.3e} ; seuil de surface ~omega/sqrt2 :'
          f' Omega/(omega_par/sqrt2) = {Om/(om_par/np.sqrt(2)):.3f}, Omega/(V/r/sqrt2) = {Om/(om_circ/np.sqrt(2)):.3f}')
# rigidites du reseau
C2 = 0.0
rho_ref = np.median(rho[(rc > 100 * KPC) & (rc < 170 * KPC)])
C2 = rho_ref * (hbar / m) * Om / 8                      # Tkachenko (Baym), de memoire
Cb = rho_ref * (hbar / m) * Om * np.median(lnb)         # flexion des lignes n_v * T_v
print(f'rho(100-170 kpc) = {rho_ref:.3e} ; module de Tkachenko C2 = {C2:.3e} Pa = {C2/L.PI0:.2e} Pi0 ;'
      f' flexion n_v T_v = {Cb:.3e} Pa = {Cb/L.PI0:.2e} Pi0')
print(f'  rapporte a K_perp requis (1,1e29 J/m) : C2 L^2 = {C2*U.L**2:.2e} J/m ; n_v T_v L^2 = {Cb*U.L**2:.2e} J/m')
# raideur de theta vs matiere
print(f'raideur de theta chi c^2 = {chi*c**2:.3e} J/m ; matiere rho (hbar/m)^2 = {rho_ref*(hbar/m)**2:.3e} J/m ;'
      f' rapport = {chi*c**2/(rho_ref*(hbar/m)**2):.2e}')

print('\n=== Q3 : frottement mutuel ===')
tH = 13.8 * GYR
print(f'Omega t_H = {Om*tH:.3f} ; periode 2pi/Omega = {2*np.pi/Om/GYR:.0f} Gyr')
for al in (5e-4, 1e-2, 0.18, 1.0):
    print(f'alpha = {al:g} : t = 1/(2 alpha Omega) = {1/(2*al*Om)/GYR:.3e} Gyr')

print('\n=== Q3 : rotation heritee (spin des halos de galaxies) ===')
H0 = 67.4e3 / (1e3 * KPC)
lam0, sig = 0.035, 0.50
Mtot = Mc + L.MB
for lab, R, Mx in (('R_200 (M_c+M_b)', (G * Mtot / (100 * H0**2))**(1 / 3), Mtot),
                   ('R_c = 172,5 kpc', 172.5 * KPC, Mtot),
                   ('R_i = 500 kpc', 500 * KPC, Mtot)):
    V = np.sqrt(G * Mx / R)
    Jinh = lam0 * np.sqrt(2) * Mc * V * R          # part de la charge
    Ominh = Jinh / Iz
    lam_st = Jst / (np.sqrt(2) * Mc * V * R)
    from math import erf, log, sqrt
    frac_below = 0.5 * (1 + erf(log(lam_st / lam0) / (sig * sqrt(2))))
    vR = Ominh * 172.5 * KPC
    print(f'{lab}: R={R/KPC:.0f} kpc V={V/1e3:.0f} km/s  J_inh={Jinh:.3e} J s = {Jinh/Jst:.1f} J*  '
          f'Omega_inh={Ominh:.3e} = {Ominh/Om:.1f} Omega  v(172,5)={vR/1e3:.1f} km/s (v/V_f)^2={(vR/Vflat)**2:.3f}'
          f'  lambda\'(J*)={lam_st:.2e}  P(lambda\'<lambda\'*)={frac_below:.1e}')
R200 = (G * Mtot / (100 * H0**2))**(1 / 3)
V200 = np.sqrt(G * Mtot / R200)
Jinh = lam0 * np.sqrt(2) * Mc * V200 * R200
Ominh = Jinh / Iz
print(f'centrifuge a R_c (Omega_inh) / g_b : {Ominh**2*172.5*KPC/ (G*L.MB/(172.5*KPC)**2):.3f}'
      f' ; (Omega)/g_b : {Om**2*172.5*KPC/(G*L.MB/(172.5*KPC)**2):.4f} ; par rapport a V_f^2/R_c : {Ominh**2*(172.5*KPC)**2/Vflat**2:.3f}')
Nv_inh = m * Ominh * (172.5 * KPC)**2 / hbar
print(f'N_v herites ~ {Nv_inh:.3e} ; L_inh/(N hbar) = {Jinh*m/(Mc*hbar):.3e}')
print(f'echange libre avec L_inh : P/P_D = (L_inh/J*)^2 (I_th/(I_th+I_z))^2 = {(Jinh/Jst)**2*(Ith/(Ith+Iz))**2:.2e}')
print(f'energie de selection d axe 2 J* L_inh / I_z = {2*Jst*Jinh/Iz:.3e} J (marge 6,173e50 J)')
print(f'temps de frottement avec Omega_inh, alpha=0.18 : {1/(2*0.18*Ominh)/GYR:.2f} Gyr ; alpha=5e-4 : {1/(2*5e-4*Ominh)/GYR:.0f} Gyr')
# chargement de J* par deplacement radial d un reseau herite
dr = 0.5 * (Om / Ominh) * 172.5 * KPC
for tact in (U.tc / 1.0466, 1.0 * GYR):
    print(f'contraction du reseau herite pour absorber J* : dr ~ {dr/KPC:.2f} kpc ; en t={tact/MYR:.2f} Myr :'
          f' v = {dr/tact/1e3:.3g} km/s')

print('\n=== Q4 : gyroscopie ===')
gam = 1 / (6.25 * MYR)
print(f'taux du dipole gamma = {gam:.3e} s^-1 ; Omega/gamma = {Om/gam:.2e} ; Omega_inh/gamma = {Ominh/gam:.2e} ; omega_D/gamma = {om/gam:.2f}')

print('\n=== Q5 : chaleur ===')
Ech = 0.75 * Vflat**2 * Mc
print(f'chaleur heritee 0,75 V^2 M_c = {Ech:.3e} J')
for fn in (0.014, 0.08, 0.15):
    Ediss = 0.5 * fn * (1 - fn) * Iz * Om**2
    print(f'f_n={fn}: dissipation de corotation normale <= {Ediss:.3e} J -> e = {Ediss/(Mc*Vflat**2):.2e} V^2')
print(f'reseau entier dissipe (borne) E_orb,min = {Eorb:.3e} J -> e = {Eorb/(Mc*Vflat**2):.2e} V^2')
Erot_inh = 0.5 * Jinh**2 / Iz
print(f'rotation heritee : E = {Erot_inh:.3e} J -> e = {Erot_inh/(Mc*Vflat**2):.3f} V^2')
Efree = Eth - Jst**2 / (2 * (Ith + Iz))
print(f'echange libre : chaleur = {Efree:.3e} J -> e = {Efree/(Mc*Vflat**2):.2f} V^2 (tolerance 0,02-0,1)')
print(f'sigma*^2 : E_theta/(M_c sigma*^2) = {Eth/(Mc*L.SIGS**2):.2f}')
