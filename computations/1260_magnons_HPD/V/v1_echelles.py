"""V1260 - Q2/Q3 : echelles de frequence. omega_D, |eta|m/hbar, frequence 'de Larmor' existante
Omega_eta(r) = |eta| h rho/(chi f) sur le profil D, et frequences naturelles du champ local a la paroi."""
import sys; sys.dont_write_bytecode = True
sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from lib1255 import *
from lib_dipole import Profile
U = Units(1.0)
a, zeta, p = 1/16, 0.16, 1.214966
om = np.sqrt(a*p)/U.tc
print(f"L={U.Lkpc:.3f} kpc  ell={U.ell/KPC:.3f} kpc  t_c={U.tc/MYR:.5f} Myr")
print(f"omega_D = sqrt(ap)/t_c = {om:.4e} s^-1 ; periode interne 2pi/omega = {2*np.pi/om/MYR:.3f} Myr")
eta = 2*SIGS**2*U.tc*np.sqrt(zeta/a); m = EV/C_LIGHT**2
print(f"|eta| m/hbar (1 eV) = {eta*m/HBAR:.4e}")
chi = 4*U.Ku/(np.pi**2*a*C_LIGHT**2)
print(f"chi = {chi:.4e} kg/m ; chi*omega/hbar = {chi*om/HBAR:.3e} m^-3 ; rho0/m = {U.rho0/m:.3e} m^-3")
# frequence-longueur : c/omega
Rl = C_LIGHT/om/KPC
print(f"c/omega = {Rl:.1f} kpc  (R50 = 549.9 kpc ; R90 = 391, R10 = 700)")
d = np.load('/home/claude/gkr/dossier_1255/V/prof_D.npz')
mo = Model('D', x=d['x']); Pr = Profile(mo, d['u'], d['M'], float(d['Mtot']))
P = Pr.P; print(f"profil D : p={P['p']:.6f} d={P['d']:.6f} b_f={P['bf']:.4f} R_c={Pr.xc*U.Lkpc:.2f} kpc")
x = mo.x; r = x*U.Lkpc
lam = Pr.lam; f = mo.f(lam); h = mo.h(lam); b = Pr.b
ratio = np.where(f > 1e-12, h*b/np.maximum(f, 1e-300)/P['bf'], 0)
for rr in (10, 50, 100, 150, 170, 172.5, 180, 300, 400, 550, 700):
    i = np.argmin(abs(r-rr)); print(f"  r={r[i]:7.2f} kpc  lam={lam[i]:.4f}  b={b[i]:.4e}  Omega_eta/omega={ratio[i]:.4e}")
# masse totale et champs a R50
Mc = float(d['Mtot'])*A0*U.L**2/G   # kg
Mtot = Mc + MB
for R in (391., 549.9, 700.):
    Rm = R*KPC
    g = G*Mtot/Rm**2; q = G*Mc/Rm**2
    OmK = np.sqrt(G*Mtot/Rm**3); Omt = np.sqrt(2*G*Mtot/Rm**3)
    print(f"R={R:5.1f} kpc : g={g:.3e} m/s2 w=q/a0={q/A0:.4f} ; Omega_K={OmK:.3e} (x{om/OmK:.0f}) ; maree={Omt:.3e} ; g/c={g/C_LIGHT:.2e} ;"
          f" c/R={C_LIGHT/Rm:.3e} (omega/(c/R)={om*Rm/C_LIGHT:.3f}) ; Phi/c2={-G*Mtot/Rm/C_LIGHT**2:.2e}")
print(f"a0/c = {A0/C_LIGHT:.3e} s^-1 ; H0 = {67.4e3/3.0856775814913673e22:.3e} s^-1 ; c/L = {C_LIGHT/U.L:.3e}")
# piege par decalage gravitationnel : p_loc = p (1 - 2 Phi/c^2) ; gradient reduit gamma = -L dp_loc/dr /Pi0
Rm = 549.9*KPC; g = G*Mtot/Rm**2
print(f"piege de decalage gravitationnel : gamma_redshift = 2 p L g/c^2 = {2*p*U.L*g/C_LIGHT**2:.3e}")
print(f"M_c = {Mc/MSUN:.5e} Msun")
