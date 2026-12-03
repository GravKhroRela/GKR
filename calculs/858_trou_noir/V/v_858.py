# Dossier 858 -- V (independant de E : grilles et trapezes, pas de quad/brentq). python3 -I -B v_858.py
import numpy as np
G=6.674e-11; MS=1.989e30; KPC=3.0857e19; PC=KPC/1e3; h=0.674
HB=1.054571817e-34; EV=1.602176634e-19; CL=2.998e8; m=3.4*EV/CL**2; Q=2.612*m**4/((2*np.pi)**1.5*HB**3)
A0=1.132e-10; B=6*A0; W0p=1.6565e-3/(16*np.pi)*B**2/(2*np.pi*G); Ups=5.96e5
def tz(f,x): return np.concatenate([[0],np.cumsum(0.5*(f[1:]+f[:-1])*np.diff(x))])
Y=np.concatenate([[0],np.geomspace(1e-8,60,200001)]); Dd=Y*(np.sqrt(1+9*Y*Y)-3*Y)
gY=B*(2*Y-Dd); gNY=2*B*(Y-Dd); PY=B*Dd/(4*np.pi*G); UY=tz(gY*np.gradient(PY,Y),Y)
def sel(gN):
    if gN>gNY[-1]: return None
    i=np.searchsorted(gNY,gN); g=np.interp(gN,gNY,gY); U=np.interp(gN,gNY,UY); return g,U
for nom,M2,mbh,Mbcg,a,z in (('1e15+BCG1e12+TN5e9',1e15,5e9,1e12,17,0.3),('3e14+BCG5e11+TN2e9',3e14,2e9,5e11,12,0.3)):
    H=67.4e3/(1e3*KPC)*np.sqrt(0.315*(1+z)**3+0.685); M=M2*MS; R2=(3*M/(4*np.pi*200*3*H**2/(8*np.pi*G)))**(1/3)
    c=10**(0.905-0.101*np.log10(M2*h/1e12))*(1+z)**-0.5; rs=R2/c
    r=np.geomspace(1e-3*PC,100*R2,400001); x=r/rs
    rho=M/(4*np.pi*rs**3*(np.log1p(c)-c/(1+c)))/(x*(1+x)**2)
    Mr=tz(4*np.pi*r**2*rho,r)+4*np.pi*rho[0]*r[0]**3/3*1.5
    Mb=(Mbcg*(r/(r+a*KPC))**2+mbh)*MS
    P=rho*G*Mr/r**2; ps=tz(P[::-1],-r[::-1])[::-1]; s2=ps/rho; n=0.84*rho/s2**1.5/Q
    rat=Mb/(0.84*Mr); rnuc=r[np.argmax(rat<4.3)]
    soft=None
    for j in np.searchsorted(r,np.geomspace(0.3*KPC,3*R2,200)):
        gN=G*Mb[j]/r[j]**2; g,U=sel(gN); Peq=(g-gN)/(4*np.pi*G); Pc=0.84*Mr[j]/(4*np.pi*r[j]**2)
        f1=U-gN*Peq-2*np.pi*G*Peq**2; f0=-gN*Pc-2*np.pi*G*Pc**2
        spr=15*0.84*rho[j]*s2[j] if n[j]>1 else 0
        if -(f1-f0)+spr-W0p-2*Ups/r[j]<=0: soft=r[j]; break
    print(f"{nom}: r_nuc = {rnuc/PC:.0f} pc ; M_b(<1pc) = {np.interp(PC,r,Mb)/MS:.2e} ; R_deg = {r[np.argmax((n<1)&(r>KPC))]/KPC:.0f} kpc ; R_souple = {soft/KPC:.1f} kpc")
