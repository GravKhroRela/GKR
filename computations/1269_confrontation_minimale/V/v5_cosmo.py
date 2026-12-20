"""1269 / V -- Q6 : cosmologie a mc^2 = 2,5-3 eV.
(a) abondance n/s requise ; (b) Affleck-Dine (operateur |Psi|^10/M_UV^6, terme A en Psi^6 ; v27 annexe) :
    n/s = 0,38 N_q (M_UV/M_Pl,red)^(3/2), N_q = 0,13-0,38 -> M_UV ; T_osc (3H = m, g* = 106,75) ;
(c) longueur de Jeans quantique comobile k_J = (16 pi G rho a^4 m^2/hbar^2)^(1/4) (Hu-Barkana-Gruzinov 2000) ;
(d) echelle de de Broglie et vitesse de dispersion d'une charge nee froide ; comparaison aux bornes Lyman-alpha
    (Irsic 2017, Rogers-Peiris 2021 ; m > 2e-20 eV) ; (e) bord cinematique : rebroussement contre seuil de densite ;
(f) composante thermique eventuelle (relique chaude a 3 eV) : contribution a Omega h^2 si elle etait thermalisee.
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1269/V')
import numpy as np
from lib1269 import *

OUT = '/home/claude/gkr/dossier_1269/V/v5_cosmo_out.txt'
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

Och2 = 0.120
rho_c_eVcm3 = Och2 * 1.05371e4          # eV/cm^3 (rho_crit/h^2 = 1.05371e-5 GeV/cm^3)
s0 = 2891.2                              # cm^-3
P(f'(a) rho_c/s = {rho_c_eVcm3/s0:.3f} eV ; n/s = {rho_c_eVcm3/s0:.3f} eV / mc^2')
for m in (1.0, 2.5, 3.0):
    ns = rho_c_eVcm3 / s0 / m
    Mlo = (ns / (0.38 * 0.38)) ** (2 / 3); Mhi = (ns / (0.38 * 0.13)) ** (2 / 3)
    MPl = 1.22089e19; gst = 106.75
    Tosc = np.sqrt(m * 1e-9 * MPl / (3 * 1.66 * np.sqrt(gst)))   # GeV
    P(f'  m = {m} eV : n/s = {ns:.3f} ; M_UV/M_Pl,red = {Mlo:.2f}-{Mhi:.2f} ; T_osc = {Tosc/1e3:.1f} TeV '
      f'(v27 : 15 TeV sqrt(m/1 eV) = {15*np.sqrt(m):.1f})')

P('\n(c) Jeans quantique (comobile), Omega_c h^2 = 0,12')
for m in (1e-22, 2e-20, 1.0, 3.0):
    kJ = 66.5 * (Och2 / 0.12) ** 0.25 * (m / 1e-22) ** 0.5     # Mpc^-1 a a = 1
    lam = 2 * np.pi / kJ
    P(f'  m = {m:.0e} eV : k_J(a=1) = {kJ:.3g} Mpc^-1 ; lambda_J = {lam*3.0857e22:.3g} m ; a z = 1100 (k_J a^1/4) : {kJ*(1/1101)**0.25:.3g} Mpc^-1')
# direct check of the formula at m = 3 eV
m_kg = 3.0 * EVKG
rho_SI = Och2 / h ** 2 * h ** 2 * 1.87847e-26   # kg/m^3 (rho_crit/h^2 = 1.878e-26)
kJ_SI = (16 * np.pi * 6.674e-11 * rho_SI * m_kg ** 2 * C_SI ** 0 / HBAR ** 2) ** 0.25
P(f'  controle direct (m = 3 eV, a = 1) : k_J = {kJ_SI:.3g} m^-1 = {kJ_SI*3.0857e22:.3g} Mpc^-1')
P(f'  masse de Jeans quantique (a = 1) ~ (4pi/3) rho_m (pi/k_J)^3 = '
  f'{4*np.pi/3*OM*RHO_CRIT*1e9*(np.pi/(kJ_SI*3.0857e22))**3:.2e} Msun')

P('\n(d) Echelles dans les galaxies')
for v in (50, 200):
    lam_dB = H_SI / (3.0 * EVKG * v * 1e3)
    P(f'  m = 3 eV, v = {v} km/s : lambda_dB = h/mv = {lam_dB*1e3:.2f} mm')
P(f'  hbar/mc a 3 eV = {HBAR/(3*EVKG*C_SI)*1e9:.1f} nm')

P('\n(e) Bord cinematique : rayon de rebroussement r_ta = (2 sqrt2/pi) V_f t0 (sphere isotherme, Kepler, sans Lambda)')
for vf in (60, 110, 170, 200, 250):
    P(f'  V_f = {vf} km/s : r_ta = {2*np.sqrt(2)/np.pi*vf*KMS_KPC_GYR*13.8:.0f} kpc ; r_f(3 eV) = {r_front_deep(vf,3.0):.0f} ; r_f(2,5 eV) = {r_front_deep(vf,2.5):.0f}')

P('\n(f) Si la charge etait une relique thermique (boson, g = 2, decouplee relativiste a g*s = 106,75) :')
for m in (2.5, 3.0):
    # Omega h^2 = m * n / rho_c ; n0 = (zeta3/pi^2) g T^3 * (3.91/g*s) ; boson
    T0 = 2.7255 * 8.617e-5   # eV
    n_g = 2 * 1.20206 / np.pi ** 2 * T0 ** 3 * (3.909 / 106.75) / (1.97327e-5) ** 3   # cm^-3
    P(f'  m = {m} eV : n = {n_g:.1f} cm^-3, Omega h^2 = {m*n_g/1.05371e4:.3f} (contre 0,12 requis) : '
      f'une relique thermique serait chaude, exclue comme composante dominante (borne de type masse des neutrinos)')
open(OUT, 'w').write('\n'.join(out) + '\n')
