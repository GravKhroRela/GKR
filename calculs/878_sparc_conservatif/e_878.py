import numpy as np, os
from scipy.optimize import brentq
G=4.30091e-6; A0=1.132e-10*3.0857e19/1e6; B=6*A0; fc=0.84; h=0.674
Dy=lambda y: y*(np.sqrt(1+9*y*y)-3*y); Yg=np.geomspace(1e-9,60,40001); gNg=2*B*(Yg-Dy(Yg)); gg=B*(2*Yg-Dy(Yg))
fK=lambda x,a=-1.750,d=4.290,g=0.595: -np.log10(10**(a*x)+1)+d*(np.log10(1+np.exp(np.minimum(x,50))))**g/(1+np.exp(10**(-x)))
krav=lambda Ms: 10**brentq(lambda l: (-1.663+11.43)+fK(l-11.43)-fK(0.0)-np.log10(Ms),8,16)
most=lambda Ms: 10**brentq(lambda l: np.log10(2*0.0351*10**l/((10**(l-11.59))**-1.376+(10**(l-11.59))**0.608))-np.log10(Ms),8,16)
mf=lambda x: np.log1p(x)-x/(1+x); rhoc=127.0
rows=[l.split() for l in open('donnees/sparc/SPARC_Lelli2016c.mrt').read().splitlines()[98:]]
for nom,shmr in (('Kravtsov',krav),('Moster',most)):
    defs=[]; worst=[]
    for t in rows:
        if len(t)<18: continue
        fn=f'donnees/sparc/rotmod/{t[0]}_rotmod.dat'
        if not os.path.exists(fn): continue
        d=np.atleast_2d(np.loadtxt(fn,comments='#')); R=d[:,0]
        Vb2=np.maximum(d[:,3]*np.abs(d[:,3])+0.5*d[:,4]**2+0.7*d[:,5]**2,1e-6); Mb=Vb2*R/G
        Ms=0.5*float(t[7])*1e9
        try: M2=shmr(Ms)
        except: M2=1e10
        R2=(3*M2/(4*np.pi*200*rhoc))**(1/3); c=10**(0.905-0.101*np.log10(M2*h/1e12)); rs=R2/c
        Mr=Mb+fc*M2*mf(R/rs)/mf(c); Ml=np.array([np.interp(Vb2[i]/R[i],gNg,gg)*R[i]/G*R[i] for i in range(len(R))])
        dv=np.max(np.maximum(0,1-np.sqrt(np.minimum(Mr/Ml,1))))
        defs.append(dv); worst.append((round(dv,3),t[0]))
    defs=np.array(defs); worst.sort(reverse=True)
    print(f"{nom}: N={len(defs)} ; loi realisable partout : {(defs==0).sum()} ; deficit <=5 % : {(defs<=0.05).sum()} ; <=10 % : {(defs<=0.10).sum()} ; median {np.median(defs):.3f} ; pires {worst[:6]}")
