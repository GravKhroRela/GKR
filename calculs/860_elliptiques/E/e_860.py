import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
G=6.674e-11; MS=1.989e30; KPC=3.0857e19; h=0.674; SIG=248e3; fc=0.84; A0=1.132e-10; B=6*A0
Dy=lambda y: y*(np.sqrt(1+9*y*y)-3*y)
def glaw(gN):
    if gN>1e3*A0: return gN+A0
    y=brentq(lambda t: 2*B*(t-Dy(t))-gN,0,1e9); return B*(2*y-Dy(y))
mf=lambda x: (x*x/2-2*x**3/3) if x<1e-3 else np.log1p(x)-x/(1+x)
for lM,fs in ((12.5,0.03),(12.75,0.02),(13.0,0.015),(13.25,0.011),(13.5,0.008)):
    M2=10**lM; H=67.4e3/(1e3*KPC); rc=3*H**2/(8*np.pi*G); M=M2*MS; R2=(3*M/(4*np.pi*200*rc))**(1/3)
    c=10**(0.905-0.101*np.log10(M2*h/1e12)); rs=R2/c; rhos=M/(4*np.pi*rs**3*mf(c))
    rho=lambda r: rhos/((r/rs)*(1+r/rs)**2); Mr=lambda r: M*mf(r/rs)/mf(c); a=0.0036*R2
    Mb=lambda r: fs*M*(r/(r+a))**2; Mt=lambda r: fc*Mr(r)+Mb(r)
    sJ=lambda r: np.sqrt(quad(lambda t: rho(np.exp(t))*G*Mt(np.exp(t))/np.exp(t),np.log(r),np.log(100*R2),limit=400)[0]/rho(r))
    rr=np.geomspace(1*KPC,R2,200); s=np.array([sJ(r) for r in rr]); above=rr[s>SIG]
    rfig=above.max()/KPC if above.size else 0.0
    D=[np.log10(G*Mt(r)/r**2/glaw(G*Mb(r)/r**2)) for r in rr if 30*KPC<=r<=rfig*KPC]
    print(f"log M200 = {lM} (M* = {fs*M2:.1e}, a = {a/KPC:.1f} kpc) : sigma_max = {s.max()/1e3:.0f} km/s ; r_fig = {rfig:.0f} kpc ; "
          + (f"Delta sur [30, r_fig] = {min(D):+.2f} a {max(D):+.2f} dex" if D else "pas de region figee au-dela de 30 kpc"))
