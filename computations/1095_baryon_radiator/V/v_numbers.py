# Order-of-magnitude numbers for dossier 1095 (verifier V). CGS units.
import numpy as np
from scipy.special import zeta
hbar=1.0546e-27; h=2*np.pi*hbar; c=2.998e10; kB=1.3807e-16; G=6.674e-8
eV=1.602e-12; mp=1.6726e-24; Msun=1.989e33; pc=3.086e18; kpc=1e3*pc; yr=3.156e7
tH=13.8e9*yr
rho_gal=0.01*Msun/pc**3
masses=[2e-20,1e-15,1e-10,1e-5,1e-2,1.8]   # eV
def cell(m_eV,sig,rho):
    m=m_eV*eV/c**2
    Tc=m*sig**2/kB                       # per-quantum Boltzmann "temperature"
    n=rho/m
    TBEC=2*np.pi*hbar**2/(m*kB)*(n/zeta(1.5))**(2/3)
    lam=h/(m*sig)                        # de Broglie wavelength
    f=n*(2*np.pi*hbar)**3/(m*sig*np.sqrt(2*np.pi))**3  # Maxwellian phase-space occupation at centre
    Mg=rho*(lam/2)**3                    # granule ("quasi-particle") mass
    Teff=f*m*sig**2/(kB*max(np.log(f),1))  # thermodynamic temperature of the degenerate (Rayleigh-Jeans) field
    Teq=(1.5*m*sig**2/(0.77*kB))**0.4*TBEC**0.6  # equilibrium T of a Bose gas with energy 1.5 m sig^2 per quantum
    return Tc,TBEC,lam,f,Mg,Teff,Teq
print("sigma  m[eV]  Tc[K]  T_BEC[K]  lambda[pc]  f  M_g[Msun]  T_eff[K]  T_eq[K]")
for sig_kms,rho in [(150,rho_gal),(1000,1e-3*Msun/pc**3)]:
    for m in masses:
        Tc,TB,lam,f,Mg,Teff,Teq=cell(m,sig_kms*1e5,rho)
        print(f"{sig_kms:5d} {m:8.1e} {Tc:9.2e} {TB:9.2e} {lam/pc:9.2e} {f:9.2e} {Mg/Msun:9.2e} {Teff:9.2e} {Teq:9.2e}")
# Gravitational granule-baryon relaxation (dynamical friction of granules on baryons), t ~ sig^3/(G^2 rho_b M_g lnL)
print("\nGranule DF time on baryons [Gyr] (sigma=150 km/s, rho_c=0.01 Msun/pc3, lnL=10)")
for rb_name,rb in [("disk 0.05",0.05),("CGM 1e-5",1e-5)]:
    for m in masses:
        Mg=cell(m,1.5e7,rho_gal)[4]
        t=(1.5e7)**3/(G**2*rb*Msun/pc**3*Mg*10)
        print(rb_name,f"{m:8.1e}",f"{t/yr/1e9:9.2e}")
# Energy budget: charge 100-300 kpc must lose 1.5 sig^2 per mass in t_H
M_shell=5e11*Msun; sig=1.4e7
E=1.5*M_shell*sig**2; L=E/tH
print("\nE_shell=%.2e erg, L_req=%.2e erg/s"%(E,L))
# CGM radiative capacity, n=1e-3 (r/30kpc)^-1.5, Lambda=3e-23
n0=1e-3; r0=30*kpc; Lam=3e-23
Lcap=4*np.pi*n0**2*r0**3*np.log(300/100)*Lam
print("L_CGM(100-300 kpc) capacity=%.2e erg/s"%Lcap)
Mb=4*np.pi*1.4*mp*n0*r0**1.5*(2/3)*((300*kpc)**1.5-(100*kpc)**1.5)
print("CGM gas mass 100-300 kpc=%.2e Msun; rho_c/rho_b=%.1f; deposited specific energy=%.1f sig^2"%(Mb/Msun,M_shell/Mb,1.5*M_shell/Mb))
# required per-mass drag rate vs recombination
Gam=1/tH; rho_b_cgm=1.4*mp*1e-4
kappa=Gam/rho_b_cgm
rho_b_rec=0.049*1.878e-29*0.674**2*1100**3
H_rec=2.18e-18*0.674/0.674*np.sqrt(0.31*1100**3*(1+1100/3400))
print("kappa=%.2e cm3/g/s; Gamma_rec=%.2e s-1, H_rec=%.2e, ratio=%.0f"%(kappa,kappa*rho_b_rec,H_rec,kappa*rho_b_rec/H_rec))
