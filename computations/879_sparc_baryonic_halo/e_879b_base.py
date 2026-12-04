DLG={}
import numpy as np, os
from scipy.optimize import brentq
exec(open('computations/878_sparc_conservative/e_878.py').read().split("rows=[")[0])
rows=[l.split() for l in open('data/sparc/SPARC_Lelli2016c.mrt').read().splitlines()[98:]]
DL=0.0
def run_one(t,shmr,DL):
    pass
for nom,shmr in (('Kravtsov',krav),):
    defs=[]; worst=[]
    for t in rows:
        if len(t)<18: continue
        fn=f'data/sparc/rotmod/{t[0]}_rotmod.dat'
        if not os.path.exists(fn): continue
        d=np.atleast_2d(np.loadtxt(fn,comments='#')); R=d[:,0]
        Vb2=np.maximum(d[:,3]*np.abs(d[:,3])+0.5*d[:,4]**2+0.7*d[:,5]**2,1e-6); Mb=Vb2*R/G
        Mbf=lambda r: np.interp(r,R,Mb,left=0)*(1 if r>=R[0] else (r/R[0])**3) if r<=R[-1] else Mb[-1]
        Ms=0.5*float(t[7])*1e9+1.33*float(t[13])*1e9
        try: M2=shmr(Ms)*10**DLG.get(t[0],0.0)
        except: M2=1e10
        R2=(3*M2/(4*np.pi*200*rhoc))**(1/3); c=10**(0.905-0.101*np.log10(M2*h/1e12)); rs=R2/c
        MN=lambda r: M2*mf(r/rs)/mf(c)
        Mr=[]
        for rf in R:
            # find r_i such that r_i MN(r_i) = rf [Mb(rf) + fc MN(r_i)]
            f=lambda ri: ri*MN(ri)-rf*(Mbf(rf)+fc*MN(ri))
            ri=brentq(f,rf*1e-3+1e-6,rf*50) if f(rf*1e-3+1e-6)<0<f(rf*50) else rf
            Mr.append(Mbf(rf)+fc*MN(ri))
        Mr=np.array(Mr); Ml=np.array([np.interp(Vb2[i]/R[i],gNg,gg)*R[i]/G*R[i] for i in range(len(R))])
        dv=np.max(np.maximum(0,1-np.sqrt(np.minimum(Mr/Ml,1)))); defs.append(dv); worst.append((round(dv,3),t[0]))
    defs=np.array(defs); worst.sort(reverse=True)
    print(f"{nom} + contraction, halo from M_bar : law achievable everywhere {(defs==0).sum()}/175 ; deficit <=5 % : {(defs<=0.05).sum()} ; <=10 % : {(defs<=0.10).sum()} ; median {np.median(defs):.3f} ; worst {worst[:5]}")
