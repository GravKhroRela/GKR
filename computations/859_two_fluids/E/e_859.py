# Study 859 -- E. python3 -I -B e_859.py
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
G=6.674e-11; MS=1.989e30; KPC=3.0857e19; h=0.674
HB=1.054571817e-34; EV=1.602176634e-19; CL=2.998e8; m=3.4*EV/CL**2; SST=2.612*m**4/((2*np.pi)**1.5*HB**3)
A0=1.132e-10; B=6*A0; fc=0.84
Dy=lambda y: y*(np.sqrt(1+9*y*y)-3*y)
def glaw(gN):
    if gN>1e3*A0: return gN+A0
    y=brentq(lambda t: 2*B*(t-Dy(t))-gN,0,1e9); return B*(2*y-Dy(y))
mf=lambda x: (x*x/2-2*x**3/3) if x<1e-3 else np.log1p(x)-x/(1+x)
def run(nom,M2,Mb,z,radii):
    H=67.4e3/(1e3*KPC)*np.sqrt(0.315*(1+z)**3+0.685); rc=3*H**2/(8*np.pi*G)
    M=M2*MS; R2=(3*M/(4*np.pi*200*rc))**(1/3); c=10**(0.905-0.101*np.log10(M2*h/1e12))*(1+z)**-0.5; rs=R2/c
    rhos=M/(4*np.pi*rs**3*mf(c)); rho=lambda r: rhos/((r/rs)*(1+r/rs)**2); Mr=lambda r: M*mf(r/rs)/mf(c)
    def fs(r):
        s2=quad(lambda x: rho(x)*G*Mr(x)/x**2,r,100*R2,limit=300)[0]/rho(r); X=fc*rho(r)/s2**1.5/SST
        return max(0.0,1-1/X), X
    out=[]
    for rk in radii:
        r=rk*KPC; gNb=G*Mb(r)/r**2
        Mn=quad(lambda x: 4*np.pi*x*x*fc*rho(x)*(1-fs(x)[0]),1e-4*KPC,r,limit=300,points=[0.01*r,0.1*r])[0]
        gl=glaw(gNb); g=gl+G*Mn/r**2; gf=G*(Mb(r)+fc*Mr(r))/r**2; f,X=fs(r)
        out.append(f"{rk} kpc: x={X:.2f} f_s={f:.2f} g/g_fig={g/gf:.2f} g/g_loi={g/gl:.2f} part_souple={(gl-gNb)/g:.2f}")
    print(nom); [print('   ',o) for o in out]
def gas(Mtot,rc,Rn):
    F=lambda r: r/rc-np.arctan(r/rc); return lambda r: Mtot*MS*F(r)/F(Rn)
g15=gas(1.2e14,150*KPC,1900*KPC); g3=gas(3.6e13,100*KPC,1270*KPC)
run('cluster 1e15 : BCG 1e12 + beta gas (1.2e14 within R200)',1e15,lambda r: 1e12*MS*(r/(r+17*KPC))**2+g15(r),0.3,(10,30,100,300))
run('cluster 3e14 : BCG 5e11 + beta gas (3.6e13)',3e14,lambda r: 5e11*MS*(r/(r+12*KPC))**2+g3(r),0.3,(10,30,100,300))
run('spiral : halo 1e12 + bulge 1e10 + disc 5e10',1e12,lambda r: 1e10*MS*(r/(r+0.7*KPC))**2+5e10*MS*(1-np.exp(-r/(3*KPC))*(1+r/(3*KPC))),0.0,(10,30,100))
run('dwarf : halo 1e10 + disc 1e9 (Rd 1.5 kpc)',1e10,lambda r: 1e9*MS*(1-np.exp(-r/(1.5*KPC))*(1+r/(1.5*KPC))),0.0,(3,10,30))
