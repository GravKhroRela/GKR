"""1257 / V -- chiffres de la phrase 'Voie de Bose' de la v27, refaits a 1 eV (m n_T et P_T a sqrt(kT/m)=200 km/s).
Lancer : python3 -I -B v4_voie_bose.py > v4_voie_bose_out.txt"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib1257 import *
u = Msun * 1e6 / kpc**3          # Msun (km/s)^2 / kpc^3 en J/m^3
for m in (6e-3, 1.2e-2, 1.0):
    kT = mass(m) * (200e3)**2
    print(f"m={m} eV : m n_T = {mass(m)*nT(m,kT)/(Msun/kpc**3):.2e} Msun/kpc3 ; P_T = {PT(m,kT)/u:.2e} Msun(km/s)^2/kpc3 = {PT(m,kT)/Pi0:.2e} Pi0")
print(f"Pi0 = {Pi0/u:.2e} Msun(km/s)^2/kpc3 ; 1.6 Pi0 = {1.6*Pi0/u:.2e}")
# Secteur primordial (v27 l.937) : n/s ~ M_UV^{3/2} independant de m ; rho_c = m n fixe => M_UV ~ m^{-2/3}
for (mref, Mref) in ((6e-3, 130.0), (1.2e-2, 40.0), (6e-3, 40.0), (1.2e-2, 130.0)):
    print(f"M_UV(1 eV) a partir de M_UV({mref} eV)={Mref} M_Pl^red : {Mref*(mref/1.0)**(2/3):.2f} M_Pl^red")
