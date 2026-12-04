# Study 858 -- E. python3 -I -B e_858.py
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
G=6.674e-11; MS=1.989e30; KPC=3.0857e19; PC=KPC/1e3; h=0.674
HB=1.054571817e-34; EV=1.602176634e-19; CL=2.998e8; m=3.4*EV/CL**2; SST=2.612*m**4/((2*np.pi)**1.5*HB**3)
A0=1.132e-10; B=6*A0; W0p=1.6565e-3/(16*np.pi)*B**2/(2*np.pi*G); Ups=5.96e5; kap,fc=10.0,0.84
mf=lambda x: (x*x/2-2*x**3/3+3*x**4/4) if x<1e-3 else np.log1p(x)-x/(1+x)
Dy=lambda y: y*(np.sqrt(1+9*y*y)-3*y)
def gy(gN):
    if gN>1e3*A0: return gN+A0,1e3
    y=brentq(lambda t: 2*B*(t-Dy(t))-gN,0,1e9); return B*(2*y-Dy(y)),y
def U(Y): return quad(lambda y: B*(2*y-Dy(y))*B*((Dy(y+1e-9)-Dy(y-1e-9))/2e-9)/(4*np.pi*G),0,Y,limit=200)[0]
cas=(('cluster 1e15 + BCG 1e12 + BH 5e9',1e15,lambda r: 1e12*MS*(r/(r+17*KPC))**2+5e9*MS,0.3),
     ('cluster 3e14 + BCG 5e11 + BH 2e9',3e14,lambda r: 5e11*MS*(r/(r+12*KPC))**2+2e9*MS,0.3),
     ('cluster 1e15 + BCG 1e12 WITHOUT BH',1e15,lambda r: 1e12*MS*(r/(r+17*KPC))**2,0.3),
     ('spiral 1e12 + bulge + disc + BH 4e6',1e12,lambda r: 1e10*MS*(r/(r+0.7*KPC))**2+5e10*MS*(1-np.exp(-r/(3*KPC))*(1+r/(3*KPC)))+4e6*MS,0.0))
for nom,M2,Mb,z in cas:
    H=67.4e3/(1e3*KPC)*np.sqrt(0.315*(1+z)**3+0.685); rc=3*H**2/(8*np.pi*G)
    M=M2*MS; R2=(3*M/(4*np.pi*200*rc))**(1/3); c=10**(0.905-0.101*np.log10(M2*h/1e12))*(1+z)**-0.5; rs=R2/c
    rhos=M/(4*np.pi*rs**3*mf(c)); rho=lambda r: rhos/((r/rs)*(1+r/rs)**2); Mr=lambda r: M*mf(r/rs)/mf(c)
    rat=lambda r: Mb(r)/(fc*Mr(r))
    rn=brentq(lambda r: rat(r)-4.3,1e-6*KPC,1e3*KPC) if rat(1e-6*KPC)>4.3 else 0.0
    def deg(r):
        s2=quad(lambda x: rho(x)*G*Mr(x)/x**2,r,100*R2,limit=200)[0]/rho(r); return fc*rho(r)/s2**1.5/SST, s2
    def D(r):
        gN=G*Mb(r)/r**2; g,y=gy(gN); Peq=(g-gN)/(4*np.pi*G); Pc=G*fc*Mr(r)/r**2/(4*np.pi*G)
        f1=U(min(y,50.0))-gN*Peq-2*np.pi*G*Peq**2; f0=-gN*Pc-2*np.pi*G*Pc**2
        x,s2=deg(r); spring=1.5*kap*fc*rho(r)*s2 if x>1 else 0.0
        return -(f1-f0)+spring-W0p-2*Ups/r, x
    Rs=None
    for r in np.geomspace(0.3*KPC,3*R2,120):
        d,x=D(r)
        if d<=0: Rs=r; break
    Rdeg=brentq(lambda r: deg(r)[0]-1,1*KPC,3*R2) if deg(3*R2)[0]<1<deg(1*KPC)[0] else float('nan')
    print(f"{nom} : M_b(<1 pc) = {Mb(PC)/MS:.2e} ; r_nuc(g_b=4,3 g_c) = {rn/PC:.0f} pc ; R_deg = {Rdeg/KPC:.0f} kpc ; "
          f"R_souple = {Rs/KPC if Rs else float('inf'):.1f} kpc (R200 = {R2/KPC:.0f})")
