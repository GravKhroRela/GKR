# Dossier 857 -- E (estimation). Masse de coeur d'amas : coeur souple (loi sourcee par BCG + gaz) contre lecture figee (NFW + BCG).
import numpy as np
from scipy.optimize import brentq
G=6.674e-11; MS=1.989e30; KPC=3.0857e19; h=0.674; A0=1.132e-10; B=6*A0
Dy=lambda y: y*(np.sqrt(1+9*y*y)-3*y)
def glaw(gN):
    if gN>1e3*A0: return gN+A0
    y=brentq(lambda t: 2*B*(t-Dy(t))-gN,0,1e9); return B*(2*y-Dy(y))
z=0.3; H=67.4e3/(1e3*KPC)*np.sqrt(0.315*(1+z)**3+0.685); RHOC=3*H**2/(8*np.pi*G)
mf=lambda x: np.log(1+x)-x/(1+x)
for M2,Mbcg,ae,Mgas100 in ((1e15,1.0e12,17,5e12),(3e14,5e11,12,1.5e12)):
    M=M2*MS; R2=(3*M/(4*np.pi*200*RHOC))**(1/3); c=10**(0.905-0.101*np.log10(M2*h/1e12))*(1+z)**-0.5; rs=R2/c
    Mn=lambda r: 0.84*M*mf(r/rs)/mf(c)
    Mb=lambda r: Mbcg*MS*(r/(r+ae*KPC))**2 + Mgas100*MS*(r/(100*KPC))**1.5   # Hernquist BCG + gaz ~ r^1.5
    print(f'M200 = {M2:.0e} : ', end='')
    for rk in (10,30,100):
        r=rk*KPC; Mfig=Mn(r)+Mb(r); Msou=glaw(G*Mb(r)/r**2)*r**2/G
        print(f'{rk} kpc : souple/fige = {Msou/Mfig:.2f} (fige {Mfig/MS:.1e}) ; ', end='')
    print()
