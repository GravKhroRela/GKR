"""Dossier 1133, verifier V: microscopic numbers vs boson mass m.
Contact g = 4 pi G kappa lambda^3 m^2 (article, 1096); a = G kappa m^3/hbar^2 (lambda=1).
"""
import numpy as np
G=6.674e-11; hbar=1.0546e-34; c=2.998e8; eV=1.783e-36  # kg per eV/c^2
kpc=3.086e19; pc=kpc/1e3; Msun=1.989e30
kappa=0.1*kpc**2
yr=3.156e7

def a_len(m_eV): m=m_eV*eV; return G*kappa*m**3/hbar**2
def sig_over_m_born(m_eV):
    return 8*np.pi*a_len(m_eV)**2/(m_eV*eV)*1e4/1e3   # m^2/kg -> cm^2/g : 1 m^2/kg = 10 cm^2/g
def k_rel(m_eV,v): return (m_eV*eV)*v/2/hbar   # relative wavenumber, reduced mass m/2
print("check unit: 1 m^2/kg =",1e4/1e3,"cm^2/g")
print("m[eV]  a[m]      sigma/m_Born[cm2/g]  k a (v=50) k a (v=200) k a(v=1000)  sigma/m_unitarity-capped(v=200)")
for m in [1e-2,1.8,10,30,100,300]:
    a=a_len(m); sb=sig_over_m_born(m)
    ka=[k_rel(m,v*1e3)*a for v in (50,200,1000)]
    k=k_rel(m,200e3)
    scap=8*np.pi*a**2/(1+(k*a)**2)/(m*eV)*10
    print(f"{m:7.3g} {a:9.3e} {sb:12.3e} {ka[0]:10.3e} {ka[1]:10.3e} {ka[2]:10.3e} {scap:12.3e}")
print("ratio sigma/m / m^5 at 1 eV:", sig_over_m_born(1.0))
# m where k a = 1 for v
for v in (50,200,1000):
    # ka = m*eV*v/2/hbar * G kappa (m eV)^3/hbar^2  ∝ m^4
    ka1=k_rel(1,v*1e3)*a_len(1)
    print(f"v={v} km/s: k a = 1 at m = {ka1**-0.25:.1f} eV")
# mean free path, rho = 0.01 Msun/pc^3, capped sigma
rho=0.01*Msun/pc**3
print("mean free path (rho=0.01 Msun/pc^3, v=200 km/s, capped):")
for m in [10,30,100,300]:
    a=a_len(m); k=k_rel(m,200e3); s=8*np.pi*a**2/(1+(k*a)**2)
    lam=1/(rho/(m*eV)*s)
    print(f"  m={m}: l_mfp = {lam:.2e} m = {lam/pc:.2e} pc; de Broglie lambda/2pi= {1/k:.2e} m")
# T_osc scaling (article) and required n/s
for m in [1.8,10,30,100,300]:
    print(f"m={m}: T_osc ~ {15*np.sqrt(m):.0f} TeV ; required n_c/s = {0.44/m:.2e}")
