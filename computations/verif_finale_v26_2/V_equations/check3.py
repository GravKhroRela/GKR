import numpy as np
from scipy.optimize import minimize_scalar
# SI constants
G=6.67430e-11; hbar=1.054571817e-34; c=299792458.; eV=1.602176634e-19; kpc=3.0856775814913673e19; Mpc=kpc*1e3
m=1*eV/c**2; kappa=0.1*kpc**2
a=G*kappa*m**3/hbar**2; sig=8*np.pi*a**2
print("a [m]",a,"sigma/m cm2/g",sig/m*1e4/1e3)
# T_osc: 3H=m, H=1.66 sqrt(g*) T^2/MPl
MPl=1.220890e19*1e9 # eV
for gs in (106.75,):
    T=np.sqrt(1.0*MPl/(3*1.66*np.sqrt(gs))); print("T_osc(m=1eV) TeV",T/1e12)
# n/s
rho_crit_h2=1.05371e-5*1e9 # eV/cm^3
s0=2891.2
print("n/s * m[eV]", 0.12*rho_crit_h2/s0)
for mm in (6e-3,1.2e-2):
    ns=0.12*rho_crit_h2/s0/mm
    for Nq in (0.1,0.3,1.0):
        print(" m",mm,"Nq",Nq,"M_UV/MPr",(ns/(0.38*Nq))**(2/3))
# H_Lambda
for H0,OL in ((67.36,0.6847),(67.66,0.6889),(70,0.7)):
    HL=H0*np.sqrt(OL); L=299792.458/HL
    print("H0",H0,"OL",OL,"c/HL Mpc",L,"a0",c**2/(L*Mpc)/np.sqrt(24))
print("H_L for 5252 Mpc",299792.458/5252)
# threshold eq: 1+delta = E^2/(0.0399 (1+z)^3)
Om=0.3111;OL=1-Om
for z in (0,1,3,10):
    E2=Om*(1+z)**3+OL; print("z",z,"1+d",E2/(0.0399*(1+z)**3))
alpha=3e-6; lam=alpha/(1-2*alpha); cc=299792.458
print("Omega_c implied by 0.0399:",0.0399*3*lam*cc**2/(2*248**2))
# M_sc
print("Msc GeV",np.sqrt(3e-6)*2.435e18)
# cluster saturation density, core bound
Gk=4.30091e-6; A0=3493.
print("13a0^2/(24 pi G s*^2) Msun/kpc3",13*A0**2/(24*np.pi*Gk*248**2))
print("3a0/4piG",3*A0/(4*np.pi*Gk)/1e6)
f=lambda x: x*x/(x-np.arctan(x)); r=minimize_scalar(f,bounds=(0.1,10),method='bounded'); print("pseudo-iso min",r.fun, r.fun*A0/(4*np.pi*Gk)/1e6)
# r from H_inf
As=2.1e-9; Mr=2.435e18; print("r(H=5e11)",2*(5e11)**2/(np.pi**2*Mr**2*As))
# 0.6% at 10 rM
x=0.1; print("dV/V", (np.sqrt(1+5/8*x)-np.sqrt(1+0.5*x))/np.sqrt(1+5/8*x))
# kappa_eq conventions: lam4/4 |Psi|^4 with rho=|Psi|^2 -> 2 pi G kappa rho^2
print("kappa_eq = lam4/(8 pi G) in rho=|Psi|^2 normalisation")
