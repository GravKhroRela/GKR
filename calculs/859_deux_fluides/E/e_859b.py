# Dossier 859 partie B -- E. python3 -I -B e_859b.py
import numpy as np
from scipy.integrate import quad
G=6.674e-11; MS=1.989e30; KPC=3.0857e19; h=0.674; SIG=248e3; fc=0.84
mf=lambda x: (x*x/2-2*x**3/3) if x<1e-3 else np.log1p(x)-x/(1+x)
def halo(M2,z):
    H=67.4e3/(1e3*KPC)*np.sqrt(0.315*(1+z)**3+0.685); rc=3*H**2/(8*np.pi*G)
    M=M2*MS; R2=(3*M/(4*np.pi*200*rc))**(1/3); c=10**(0.905-0.101*np.log10(M2*h/1e12))*(1+z)**-0.5; rs=R2/c
    rhos=M/(4*np.pi*rs**3*mf(c)); return R2,(lambda r: rhos/((r/rs)*(1+r/rs)**2)),(lambda r: M*mf(r/rs)/mf(c))
def sigJ(r,rho,Mtot,R2):
    # integrale en ln r (lecon de 809)
    f=lambda t: rho(np.exp(t))*G*Mtot(np.exp(t))/np.exp(t)
    return np.sqrt(quad(f,np.log(r),np.log(100*R2),limit=400)[0]/rho(r))
cas=(('amas 1e15 + BCG 1e12 + TN 5e9',1e15,0.3,lambda r: 1e12*MS*(r/(r+17*KPC))**2+5e9*MS),
     ('amas 3e14 + BCG 5e11 + TN 2e9',3e14,0.3,lambda r: 5e11*MS*(r/(r+12*KPC))**2+2e9*MS),
     ('spirale 1e12 (bulbe+disque+TN 4e6)',1e12,0.0,lambda r: 1e10*MS*(r/(r+0.7*KPC))**2+5e10*MS*(1-np.exp(-r/(3*KPC))*(1+r/(3*KPC)))+4e6*MS),
     ('naine 1e10 (disque 1e9)',1e10,0.0,lambda r: 1e9*MS*(1-np.exp(-r/(1.5*KPC))*(1+r/(1.5*KPC)))))
for nom,M2,z,Mb in cas:
    R2,rho,Mr=halo(M2,z); Mt=lambda r: fc*Mr(r)+Mb(r)
    rr=(0.01,0.1,0.3,1,3,10,30,100,150,300)
    s=[sigJ(r*KPC,rho,Mt,R2)/1e3 for r in rr]
    print(nom+' : '+' | '.join(f'{r} kpc {v:.0f}' for r,v in zip(rr,s))+f'  (km/s ; R200 = {R2/KPC:.0f} kpc)')
print('B3 : sigma_J a 10 kpc, halo NFW seul + baryons 0,05 M200 en Hernquist a = 0,015 R200')
for lM in np.arange(11.5,14.01,0.25):
    M2=10**lM; R2,rho,Mr=halo(M2,0.0); a=0.015*R2; Mt=lambda r: fc*Mr(r)+0.05*M2*MS*(r/(r+a))**2
    print(f'  log M200 = {lM:.2f} : sigma_J(10 kpc) = {sigJ(10*KPC,rho,Mt,R2)/1e3:.0f} km/s')
