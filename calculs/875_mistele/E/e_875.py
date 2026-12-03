import numpy as np
from scipy.optimize import brentq
G=4.30091e-6; A0=1.132e-10*3.0857e19/1e6; B=6*A0; fc=0.84; h=0.674
Dy=lambda y: y*(np.sqrt(1+9*y*y)-3*y); Yg=np.geomspace(1e-9,60,40001); gNg=2*B*(Yg-Dy(Yg)); gg=B*(2*Yg-Dy(Yg))
law=lambda gN: np.interp(gN,gNg,gg) if gN<gNg[-1] else gN+A0
fK=lambda x,a=-1.750,d=4.290,g=0.595: -np.log10(10**(a*x)+1)+d*(np.log10(1+np.exp(x)))**g/(1+np.exp(10**(-x)))
krav=lambda Ms: 10**brentq(lambda l: (-1.663+11.43)+fK(l-11.43)-fK(0.0)-np.log10(Ms),9,16)
mf=lambda x: np.log1p(x)-x/(1+x)
rows={}
for l in open('donnees/donnees_web/mistele24_table1_mrt.txt').read().splitlines()[26:]:
    if len(l)<30: continue
    smp=l[:24].strip(); R=float(l[25:32])
    vals=[]
    for b in range(4):
        o=33+21*b; seg=l[o:o+20]
        try: vals.append((float(seg[0:6]),float(seg[7:13]),float(seg[14:20])))
        except: vals.append(None)
    rows.setdefault(smp,[]).append((R,vals))
lMb=[10.2,10.65,10.95,11.25]; lMs=[10.2,10.5,10.85,11.1]
lmA=np.array([10.5,11.5,12.0]); alA=np.array([0.22,0.41,0.56])
def models(k):
    Mb=10**lMb[k]; M2=krav(10**lMs[k]); R2=(M2/(4/3*np.pi*200*136.0*h*h/0.674**2*0.674**2))**(1/3)
    # rho_crit = 277.5 h^2 Msol/kpc^3 * 1e-9 -> 136 Msol/kpc^3 pour h=0,7 ; on prend 127 (h=0,674)
    R2=(3*M2/(4*np.pi*200*127.0))**(1/3); c=10**(0.905-0.101*np.log10(M2*h/1e12)); rs=R2/c
    MN=lambda r: M2*mf(r/rs)/mf(c)
    Mlaw=lambda r: law(G*Mb/r**2)*r*r/G
    def Medge(Re):
        Me=Mlaw(Re); dep=max(0.0,Mb+fc*MN(Re)-Me)
        return lambda r: Mlaw(r) if r<=Re else Me+dep+fc*(MN(r)-MN(Re))
    a4=float(np.interp(np.log10(M2),lmA,alA))
    return {'loi':Mlaw,'LCDM':lambda r: Mb+fc*MN(r),'v4':Medge(a4*R2),'v3':Medge(1.54*R2)},R2,a4
res={}
for smp in ('All','LTG','ETG'):
    for Rmax in (300,1000):
        chi={m:0.0 for m in ('loi','LCDM','v4','v3')}; n=0
        for k in range(4):
            mods,R2,a4=models(k)
            for R,vals in rows[smp]:
                v=vals[k]
                if v is None or R>Rmax: continue
                s2=v[1]**2+v[2]**2; n+=1
                for m,M in mods.items(): chi[m]+=(v[0]-np.sqrt(G*M(R)/R))**2/s2
        print(f"{smp:3s} R<={Rmax:4d} kpc (N={n:2d}) : "+' ; '.join(f"{m} {chi[m]:6.1f} ({chi[m]-chi['loi']:+6.1f})" for m in chi))
print("\nBords v4 (kpc) et R200 :",[ (round(models(k)[2]*models(k)[1]),round(models(k)[1])) for k in range(4)])
for k in range(4):
    mods,R2,a4=models(k)
    print(f"tranche {k+1} : V_c(100/300/1000 kpc) loi {[round(np.sqrt(G*mods['loi'](r)/r)) for r in (100,300,1000)]} ; v4 {[round(np.sqrt(G*mods['v4'](r)/r)) for r in (100,300,1000)]} ; LCDM {[round(np.sqrt(G*mods['LCDM'](r)/r)) for r in (100,300,1000)]} ; obs All {[round(v[k][0]) if v[k] else None for R,v in rows['All'] if R in (115.88,291.07,993.86)]}")
