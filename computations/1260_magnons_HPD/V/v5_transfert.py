"""V1260 - Q4 : transfert. (a) identite de capacite n/hbar = sqrt(2 p Pi0 chi)/hbar (independante du mecanisme) ;
(b) ordre de grandeur des magnons par atome dans le HPD de 3He-B (entrees de memoire, non verifiees) ;
(c) frequences orbitales du profil D comparees a omega ; (d) seuil du piege en unites SI."""
import sys; sys.dont_write_bytecode = True
sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from lib1255 import *
U = Units(1.0); a, zeta, p = 1/16, 0.16, 1.214966
om = np.sqrt(a*p)/U.tc; chi = 4*U.Ku/(np.pi**2*a*C_LIGHT**2)
n = np.sqrt(2*p*PI0*chi)
print(f"(a) n_mec = sqrt(2 p Pi0 chi) = {n:.4e} kg/(m s) ; n/hbar = {n/HBAR:.3e} m^-3 (= chi omega/hbar = {chi*om/HBAR:.3e})")
m = EV/C_LIGHT**2
for b in (1.0, 2.7556):
    print(f"    par porteur a rho = {b} rho0 : n/(hbar rho/m) = {n/HBAR/(b*U.rho0/m):.3e}")
# (b) 3He-B, HPD : magnons par atome ~ (hbar w_L/4)(3/(2 E_F*)) (1-cos b) (chi_B/chi_N)/(1+F0a)
hb = HBAR; m3 = 3.016*1.66054e-27; nHe = 1.6e28; mstar = 2.8*m3; F0a = -0.70; chiBN = 0.3
kF = (3*np.pi**2*nHe)**(1/3); EF = hb**2*kF**2/(2*mstar)
for fL in (0.5e6, 1e6):
    wL = 2*np.pi*fL
    nm = (hb*wL/4)*(3/(2*EF))*(1-np.cos(np.radians(104)))*chiBN/(1+F0a)
    print(f"(b) 3He-B, f_L = {fL/1e6:.1f} MHz : E_F* = {EF/KB:.2f} K ; magnons par atome (beta=104 deg) ~ {nm:.1e}  -> rapport GKR/He3 ~ {5.379e22/nm:.0e}")
# (c) rayon ou V_c/r = omega (baryons de Plummer + loi g = sqrt(a0 g_b) + g_b approx)
r = np.geomspace(0.01, 600, 20000)*KPC
gb = G*MB*r/(r**2+(RB_KPC*KPC)**2)**1.5
g = gb + np.sqrt(A0*gb)
Om = np.sqrt(g/r)
i = np.argmin(abs(Om-om))
print(f"(c) frequence orbitale = omega a r = {r[i]/KPC:.2f} kpc (V_c = {np.sqrt(g[i]*r[i])/1e3:.0f} km/s) ; a 8 kpc : Omega/omega = {np.interp(8*KPC, r, Om)/om:.3f} ; a 172.5 kpc : {np.interp(172.5*KPC, r, Om)/om:.2e}")
# (d) seuil du piege (v3/v4) : T_inf/w_r ~ 0.087-0.089
for t in (0.087, 0.0894):
    print(f"(d) T_inf = {t} omega = {t*om:.3e} s^-1 ; periode associee {2*np.pi/(t*om)/MYR:.0f} Myr ; variation lineaire equivalente sur 700 kpc : {t*om/700:.2e} s^-1/kpc")
Mtot = 1.23340352e12*MSUN + MB; R = 549.9*KPC
print(f"    decalage de Tolman a R50 : omega g/c^2 = {om*G*Mtot/R**2/C_LIGHT**2*KPC:.2e} s^-1/kpc ; deficit vs seuil 3.26e-18 : x{3.264e-18/(om*G*Mtot/R**2/C_LIGHT**2*KPC):.1e}")
print(f"    Omega_K(R50) = {np.sqrt(G*Mtot/R**3):.2e} s^-1 ; T_inf/Omega_K = {0.0894*om/np.sqrt(G*Mtot/R**3):.0f} ; H0 = 2.18e-18 ; c/l = {C_LIGHT/U.ell:.3e} (T_inf = {0.0894*om/(C_LIGHT/U.ell):.4f} c/l)")
