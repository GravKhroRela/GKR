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
FCGM=0.0
DLOG=0.0
def models(k):
    Mb=10**lMb[k]; M2=krav(10**lMb[k])*10**DLOG; R2=(M2/(4/3*np.pi*200*136.0*h*h/0.674**2*0.674**2))**(1/3)
    # rho_crit = 277.5 h^2 Msol/kpc^3 * 1e-9 -> 136 Msol/kpc^3 pour h=0,7 ; on prend 127 (h=0,674)
    R2=(3*M2/(4*np.pi*200*127.0))**(1/3); c=10**(0.905-0.101*np.log10(M2*h/1e12)); rs=R2/c
    MN=lambda r: M2*mf(r/rs)/mf(c)
    def Mbr(r):
        rc=0.1*R2; x=np.minimum(r,R2)/rc; xs=R2/rc
        F=lambda X: np.trapezoid((1+np.linspace(0,X,400)**2)**(-1.5*0.45)*np.linspace(0,X,400)**2,np.linspace(0,X,400))
        return Mb+FCGM*0.157*M2*F(x)/F(xs)
    Mlaw=lambda r: law(G*Mbr(r)/r**2)*r*r/G
    def Medge(Re):
        Me=Mlaw(Re); dep=max(0.0,Mb+fc*MN(Re)-Me)
        return lambda r: Mlaw(r) if r<=Re else Me+dep+fc*(MN(r)-MN(Re))
    a4=float(np.interp(np.log10(M2),lmA,alA))
    def Mreal(r):
        f=lambda ri: ri*MN(ri)-r*(Mbr(r)+fc*MN(ri))
        try: ri=brentq(f,r*1e-3,r*50)
        except Exception: ri=r
        return Mbr(r)+fc*MN(ri)
    rg=np.geomspace(5,3*R2,300); d=np.array([Mlaw(r)-Mreal(r) for r in rg])
    idx=np.where((d[:-1]<=0)&(d[1:]>0))[0]; RG=rg[idx[-1]] if idx.size else (3*R2 if d[-1]<=0 else 0.0)
    MG=lambda r: Mlaw(r) if r<RG else Mreal(r)
    return {'loi':Mlaw,'LCDM':Mreal,'G':MG,'v3':Medge(1.54*R2)},R2,RG

import io, contextlib
src=open('calculs/838_plateau_lentilles/E/e_838.py').read().split('def DS2h')[0]
ns={}
with contextlib.redirect_stdout(io.StringIO()): exec(src,ns)
Dz2=ns['Dgr'](0.2)**2; AMPx=ns['AMP']; kk=ns['kk']; Pk0=ns['Pk0']; lk=ns['lk']; hh=ns['h']; MPCm=ns['MPC']; rhom=ns['OMM']*ns['RHOC']; Gsi=6.674e-11
def ge(Rkpc,b):
    Rm=Rkpc*3.0857e19; x=kk*(1.2)*Rkpc/1e3*hh
    integ=np.trapezoid(AMPx*Dz2*Pk0*np.exp(-(kk/50)**2)*(np.sin(x)/x-np.cos(x))*kk,lk*np.log(10))*(MPCm/hh)**2
    return 4*Gsi/Rm*b*rhom*1.2/(2*np.pi)*integ   # m/s^2
BE=[0.3,0.57,0.95,1.25]

res={}
FB=1.0
GHx0,GHw0=np.polynomial.hermite_e.hermegauss(5); GHx=GHx0; GHw=GHw0/GHw0.sum()
for SIG,FCGM in ((0.15,0.0),(0.15,0.3),(0.20,0.0),(0.20,0.3)):
 print('sigma =',SIG,end=' ; ')
 print('f_CGM =',FCGM)
 for smp in ('All','LTG','ETG'):
     for Rmax in (300,1000):
         chi={m:0.0 for m in ('loi','LCDM','G','v3')}; n=0
         for k in range(4):
             mods,R2,a4=models(k)
             for R,vals in rows[smp]:
                 v=vals[k]
                 if v is None or R>Rmax: continue
                 s2=v[1]**2+v[2]**2; n+=1
                 g2=ge(R,BE[k]*FB)*R*3.0857e19/1e6
                 for m in mods:
                     vv=0.0
                     for xg,wg in zip(GHx,GHw):
                         globals()['DLOG']=SIG*xg; mm=models(k)[0]; vv+=wg*(G*mm[m](R)/R)
                     globals()['DLOG']=0.0
                     chi[m]+=(v[0]-np.sqrt(vv+g2))**2/s2
         print(f"{smp:3s} R<={Rmax:4d} kpc (N={n:2d}) : "+' ; '.join(f"{m} {chi[m]:6.1f} ({chi[m]-chi['loi']:+6.1f})" for m in chi))
