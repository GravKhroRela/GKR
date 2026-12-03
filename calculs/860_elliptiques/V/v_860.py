# 860 -- V independant (grille, trapezes, loi par interpolation tabulee)
import numpy as np
G=6.674e-11; MS=1.989e30; KPC=3.0857e19; h=0.674; A0=1.132e-10; B=6*A0
def tz(f,x): return np.concatenate([[0],np.cumsum(0.5*(f[1:]+f[:-1])*np.diff(x))])
Y=np.geomspace(1e-9,1e4,400001); Dd=Y*(np.sqrt(1+9*Y*Y)-3*Y); gNY=2*B*(Y-Dd); gY=B*(2*Y-Dd)
for lM,fs in ((12.5,0.03),(13.0,0.015),(13.25,0.011),(13.5,0.008)):
    M=10**lM*MS; R2=(3*M/(4*np.pi*200*3*(67.4e3/(1e3*KPC))**2/(8*np.pi*G)))**(1/3); c=10**(0.905-0.101*np.log10(10**lM*h/1e12)); rs=R2/c
    r=np.geomspace(1e-5*KPC,100*R2,300001); x=r/rs; rho=1/(x*(1+x)**2); Mn=tz(4*np.pi*r*r*rho,r); k=M/np.interp(R2,r,Mn); rho*=k; Mn*=k
    Mb=fs*M*(r/(r+0.0036*R2))**2; Mt=0.84*Mn+Mb; s=np.sqrt(tz((rho*G*Mt/r**2)[::-1],-r[::-1])[::-1]/rho)
    sel=(r>KPC)&(r<R2)&(s>248e3); rf=r[sel].max()/KPC if sel.any() else 0
    w=(r>=30*KPC)&(r<=rf*KPC); gN=G*Mb/r**2; gl=np.interp(gN,gNY,gY); D=np.log10(G*Mt/r**2/gl)[w]
    print(f"{lM}: sigma_max {s[(r>KPC)&(r<R2)].max()/1e3:.0f} ; r_fig {rf:.0f} kpc ; "+(f"Delta {D.min():+.2f}..{D.max():+.2f}" if D.size else "rien au-dela de 30 kpc"))
