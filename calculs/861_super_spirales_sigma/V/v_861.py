# V independant (grille, trapezes) sur les objets decisifs
import numpy as np
G=6.674e-11; MS=1.989e30; KPC=3.0857e19; h=0.674
def tz(f,x): return np.concatenate([[0],np.cumsum(0.5*(f[1:]+f[:-1])*np.diff(x))])
for n,lMh,Ms,Mg,Rd in (('NGC5635',13.4,11.2,10.2,4.79),('UGC12591',14.0,11.6,10.0,7.17),('UGC12811',12.8,11.6,10.3,9.77),('NGC1167',12.7,11.2,10.3,3.85)):
    M=10**lMh*MS; R2=(3*M/(4*np.pi*200*3*(67.4e3/(1e3*KPC))**2/(8*np.pi*G)))**(1/3); c=10**(0.905-0.101*np.log10(10**lMh*h/1e12)); rs=R2/c
    r=np.geomspace(1e-5*KPC,100*R2,300001); x=r/rs; rho=1/(x*(1+x)**2); Mn=tz(4*np.pi*r*r*rho,r); k=M/np.interp(R2,r,Mn); rho*=k; Mn*=k
    R=Rd*KPC; Mb=10**Ms*MS*(1-np.exp(-r/R)*(1+r/R))+10**Mg*MS*(1-np.exp(-r/(2*R))*(1+r/(2*R)))
    s=np.sqrt(tz((rho*G*(0.84*Mn+Mb)/r**2)[::-1],-r[::-1])[::-1]/rho)/1e3
    w=np.interp(np.array([4,8])*R,r,s); print(f"{n}: sigma_J(4 Rd) = {w[0]:.0f}, sigma_J(8 Rd) = {w[1]:.0f} km/s")
