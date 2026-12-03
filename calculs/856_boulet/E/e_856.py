# Dossier 856 -- E. Amas du Boulet sous F2'' : degenerescence (nombre d'occupation) du condensat. python3 -I -B e_856.py
import numpy as np
from scipy.integrate import quad
G=6.674e-11; MS=1.989e30; KPC=3.0857e19; h=0.674
HB=1.054571817e-34; EV=1.602176634e-19; CL=2.998e8; m=3.4*EV/CL**2
SST=2.612*m**4/((2*np.pi)**1.5*HB**3)
z=0.296; H=67.4e3/(1e3*KPC)*np.sqrt(0.315*(1+z)**3+0.685); RHOC=3*H**2/(8*np.pi*G)
mf=lambda x: np.log(1+x)-x/(1+x)
for nom,M2,cfix in (('Boulet, amas principal',1.5e15,None),('Boulet, sous-amas',1.5e14,None),('Sous-amas, concentration x2',1.5e14,2.0)):
    M=M2*MS; R2=(3*M/(4*np.pi*200*RHOC))**(1/3); c=10**(0.905-0.101*np.log10(M2*h/1e12))*(1+z)**-0.5
    if cfix: c*=cfix
    rs=R2/c; rhos=M/(4*np.pi*rs**3*mf(c)); rho=lambda r: rhos/((r/rs)*(1+r/rs)**2); Mr=lambda r: M*mf(r/rs)/mf(c)
    out=[]
    for rk in (10,30,100,300,1000):
        r=rk*KPC; s2=quad(lambda x: rho(x)*G*Mr(x)/x**2,r,100*R2,limit=200)[0]/rho(r)
        x=(0.84*rho(r)/s2**1.5)/SST; out.append(f'{rk} kpc: n.lambda3/2,612 = {x:.3f} (sigma {np.sqrt(s2)/1e3:.0f} km/s)')
    print(nom+' : R200 = %.0f kpc, c = %.1f | '%(R2/KPC,c)+' | '.join(out))
# vitesse acoustique de l'horloge en phase figee (traite) : c_T = c sqrt(2 Delta_inf), Delta_inf in [3e-5, 1e-2]
for D in (3e-5,1e-3,1e-2): print(f'Delta_inf = {D:g} : c_T = {CL*np.sqrt(2*D)/1e3:.0f} km/s (collision du Boulet ~ 3000-4700 km/s)')
