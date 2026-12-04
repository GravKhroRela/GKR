# 859B -- independent V (log grid, trapezia, NFW mass integrated numerically). python3 -I -B v_859b.py
import numpy as np
G=6.674e-11; MS=1.989e30; KPC=3.0857e19; h=0.674
def tz(f,x): return np.concatenate([[0],np.cumsum(0.5*(f[1:]+f[:-1])*np.diff(x))])
for nom,M2,z,Mb in (('cluster 1e15',1e15,0.3,lambda r: 1e12*MS*(r/(r+17*KPC))**2+5e9*MS),('cluster 3e14',3e14,0.3,lambda r: 5e11*MS*(r/(r+12*KPC))**2+2e9*MS),
                    ('spirale 1e12',1e12,0.0,lambda r: 1e10*MS*(r/(r+0.7*KPC))**2+5e10*MS*(1-np.exp(-r/(3*KPC))*(1+r/(3*KPC)))+4e6*MS)):
    H=67.4e3/(1e3*KPC)*np.sqrt(0.315*(1+z)**3+0.685); M=M2*MS; R2=(3*M/(4*np.pi*200*3*H**2/(8*np.pi*G)))**(1/3)
    c=10**(0.905-0.101*np.log10(M2*h/1e12))*(1+z)**-0.5; rs=R2/c
    r=np.geomspace(1e-6*KPC,100*R2,300001); x=r/rs; rho=1/(x*(1+x)**2)
    Mn=tz(4*np.pi*r**2*rho,r)+2*np.pi*rho[0]*r[0]**3; i2=np.searchsorted(r,R2); rho*=M/Mn[i2]; Mn*=M/Mn[i2]
    Mt=0.84*Mn+Mb(r); I=tz((rho*G*Mt/r**2)[::-1],-r[::-1])[::-1]; s=np.sqrt(I/rho)/1e3
    rr=np.array([0.1,0.3,1,3,10,30,100,150]); v=np.interp(rr*KPC,r,s)
    print(nom+': '+' | '.join(f'{a:g} kpc {b:.0f}' for a,b in zip(rr,v))+f' ; min over [1,150] kpc = {s[(r>KPC)&(r<150*KPC)].min():.0f} ; max over [0.01 ; 300] = {s[(r>0.01*KPC)&(r<300*KPC)].max():.0f}')
