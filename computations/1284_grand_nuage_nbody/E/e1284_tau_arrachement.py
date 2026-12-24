"""1284 — Grand Nuage : contact entre modes (profondeur optique) et arrachement par pression dynamique.

Charge soutenue de la Voie lactée : rho_s = V_f^2/(4 pi G r^2), V_f = (G M_b a0)^(1/4), M_b = 8e10 Msun.
Contact de cohésion : a_s = G kappa m^3/hbar^2, sigma = 8 pi a_s^2 ; contact induit : sigma x (f/(1+F0s))^2.
Arrachement d'une charge froide liée par sa gravité : rho_s(50 kpc) v^2 = rho_H(R) G M(<R)/R.
Le code à N corps est e1284_lmc.c (gcc -O3 e1284_lmc.c -lm ; arguments : M_b lnLambda M0 a_H N T_retro M_baryons).
"""
import numpy as np
from scipy.optimize import brentq
G = 6.674e-11; c = 2.998e8; eV = 1.602e-19; hbar = 1.0546e-34; kpc = 3.086e19; Msun = 1.989e30
a0 = 1.132e-10; m = 3.0 * eV / c**2
Vf = (G * 8e10 * Msun * a0)**0.25
rho_s = lambda r: Vf**2 / (4 * np.pi * G * r**2)
kap = 0.1 * kpc**2; a_s = G * kap * m**3 / hbar**2; sig_c = 8 * np.pi * a_s**2
tau_c = Vf**2 / (4 * np.pi * G * m * 50 * kpc) * sig_c
print(f"V_f = {Vf / 1e3:.0f} km/s ; a_s = {a_s * 1e9:.3f} nm ; tau(cohésion) depuis 50 kpc = {tau_c:.1e}")
for f in (0.4, 1, 5):
    for F0 in (0, 10, 100):
        print(f"  contact induit f={f}, F0s={F0}: tau = {tau_c * (f / (1 + F0))**2:.1e}")
v = 321e3
for M, a in ((1.4e11, 20), (2.5e11, 25), (1.4e11, 10)):
    rho = lambda R: M * Msun * a * kpc / (2 * np.pi * R * (R + a * kpc)**3)
    Menc = lambda R: M * Msun * R**2 / (R + a * kpc)**2
    Rs = brentq(lambda R: rho(R) * G * Menc(R) / R - rho_s(50 * kpc) * v**2, 0.05 * kpc, 300 * kpc)
    print(f"Hernquist M={M:.1e}, a={a} kpc : R_arrachement = {Rs / kpc:.1f} kpc, masse retenue = {Menc(Rs) / Msun:.1e} Msun")
