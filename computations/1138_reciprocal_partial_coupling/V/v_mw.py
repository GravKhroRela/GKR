"""Order-of-magnitude MW numbers for T4 (spherical approximations).
Baryons: Hernquist bulge 1e10 (a=0.6 kpc) + exponential disk 5e10 (Rd=2.6 kpc) treated spherically
(enclosed mass of the disk), gas folded into disk. Law phantom density rho_ph = (1/4piG r^2) d(r^2 psi)/dr."""
import numpy as np
from scipy.optimize import brentq
G = 4.30091e-6  # kpc (km/s)^2/Msun
a0 = 1.132e-10*3.0857e19/1e6
def Vp(p): return 2*p*((1-p)**-0.5-1)
def qlaw(gb): return brentq(lambda q: Vp(q)-gb, 0, 1-1e-15, xtol=1e-15)
Mbul, abul, Md, Rd = 1e10, 0.6, 5e10, 2.6
def Mb(r):
    x=r/Rd
    return Mbul*r**2/(r+abul)**2 + Md*(1-np.exp(-x)*(1+x))
def psi(r): return qlaw(G*Mb(r)/r**2/a0)*a0
def rho_ph(r, h=1e-3):
    f=lambda x: x*x*psi(x)
    return (f(r+h)-f(r-h))/(2*h)/(4*np.pi*G*r*r)  # Msun/kpc^3
M200,c,rhoc=1e12,10.,136.
R200=(3*M200/(4*np.pi*200*rhoc))**(1/3); rs=R200/c
mu=lambda x: np.log(1+x)-x/(1+x)
rho_nfw=lambda r: M200/(4*np.pi*rs**3*mu(c))/((r/rs)*(1+r/rs)**2)
for r in [3,4,5,8.2]:
    g=G*Mb(r)/r**2+psi(r)
    print(f"r={r} kpc: Vc={np.sqrt(g*r):.0f} km/s, g/a0={g/a0:.2f}, nu=g/gN={g/(g-psi(r)):.2f}, "
          f"rho_ph={rho_ph(r)/1e9:.4f} Msun/pc^3, rho_NFW={rho_nfw(r)/1e9:.4f}")
r0=8.2
rp=rho_ph(r0)/1e9
print(f"Sigma_1.1 contribution of a spherical charge with rho_ph(R0): 2*1100*rho = {2*1100*rp:.1f} Msun/pc^2")
