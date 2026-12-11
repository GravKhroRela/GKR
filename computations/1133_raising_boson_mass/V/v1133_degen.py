"""Degeneracy D = n * lambda_T^3, lambda_T = sqrt(2 pi hbar^2/(m k T)), kT = m sigma^2.
Return masses where D = 2.612 (BEC onset) and D = 0.1 (clearly non-degenerate); D ∝ m^-4.
Also gas parameter n a^3 and quantum Jeans lengths."""
import numpy as np
G=6.674e-11; hbar=1.0546e-34; eV=1.783e-36; kpc=3.086e19; pc=kpc/1e3; Msun=1.989e30
kappa=0.1*kpc**2
Gk=4.301e-6  # kpc (km/s)^2 / Msun
def D(rho_Msun_kpc3, sig_kms, m_eV):
    rho=rho_Msun_kpc3*Msun/kpc**3; m=m_eV*eV; s=sig_kms*1e3
    return rho/m*(2*np.pi*hbar**2/(m**2*s**2))**1.5
def m_at(Dt, rho, sig):
    return (D(rho,sig,1.0)/Dt)**0.25
def rho_iso(V,r): return V**2/(4*np.pi*Gk*r**2)   # Msun/kpc^3, isothermal sigma=V/sqrt2
envs=[
 ("cluster core 10-20 kpc (1130 range)", 3e7, 700),
 ("cluster core dense",                 3e8, 600),
 ("cluster core light",                 1e7, 900),
 ("MW corotation 6.6 kpc (0.013 Msun/pc3, V=230)", 1.3e7, 230/np.sqrt(2)),
 ("MW solar 8 kpc (0.01, V=230)", 1.0e7, 230/np.sqrt(2)),
 ("MW 30 kpc iso V=200", rho_iso(200,30), 200/np.sqrt(2)),
 ("MW 100 kpc iso V=200", rho_iso(200,100), 200/np.sqrt(2)),
 ("dwarf centre DDO154-like 0.03 Msun/pc3, sigma=15", 3e7, 15),
 ("dwarf centre 0.1 Msun/pc3, sigma=15", 1e8, 15),
 ("dwarf centre 0.3 Msun/pc3, sigma=10", 3e8, 10),
 ("dSph-like 1 Msun/pc3, sigma=8", 1e9, 8),
 ("dwarf 1 kpc, V=50 iso", rho_iso(50,1.0), 50/np.sqrt(2)),
]
print(f"{'environment':52s} {'rho[Msun/kpc3]':>14s} {'sig':>6s} {'m(D=2.6)':>9s} {'m(D=0.1)':>9s}  D at 10/30/100/300 eV")
for name,rho,s in envs:
    Ds=[D(rho,s,m) for m in (10,30,100,300)]
    print(f"{name:52s} {rho:14.3e} {s:6.1f} {m_at(2.612,rho,s):9.1f} {m_at(0.1,rho,s):9.1f}  "+" ".join(f"{x:8.1e}" for x in Ds))
print()
# gas parameter n a^3 (dilute kinetic theory needs << 1)
print("gas parameter n a^3 :")
for name,rho in [("0.01 Msun/pc3",1e7),("0.1",1e8),("1",1e9)]:
    row=[]
    for m in (10,30,100,300):
        a=G*kappa*(m*eV)**3/hbar**2; n=rho*Msun/kpc**3/(m*eV); row.append(n*a**3)
    print(f"  rho={name:14s} "+" ".join(f"{x:9.2e}" for x in row))
# cohesion/thermal pressure ratio: 2 pi G kappa rho^2 / (rho sigma^2), m-independent
print("cohesion-to-thermal pressure ratio 2piG kappa rho/sigma^2 (m-independent):")
for name,rho,s in envs:
    print(f"  {name:52s} {2*np.pi*Gk*0.1*rho/s**2:8.3f}")
# quantum Jeans length today at cosmic mean DM density
rho_cos=0.12/0.674**2*2.775e11*0.674**2 *1e-9  # Omega_c rho_crit in Msun/kpc^3 (rho_crit h^-2 = 2.775e11 Msun/Mpc^3 h^2)
rho_cos_SI=rho_cos*Msun/kpc**3
print("cosmic mean DM density:",rho_cos,"Msun/kpc^3")
for m in (2e-20,10,300):
    lJ=(np.pi**3*hbar**2/(G*rho_cos_SI*(m*eV)**2))**0.25
    print(f"  m={m:g} eV: quantum Jeans length today = {lJ/kpc:.3e} kpc")
