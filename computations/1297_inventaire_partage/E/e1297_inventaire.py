"""1297 — Inventaire de la charge avec partage de l'espace entre domaines (un seul mode par lieu).
Catalogue : Kourkchi & Tully 2017 (VizieR J/ApJ/843/16, table3), fichier TSV passé en argument (non versionné).
Usage : python e1297_inventaire.py chemin/J_ApJ_843_16_table3.tsv
"""
import sys, io, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.integrate import quad
lines=[l for l in open(sys.argv[1]) if not l.startswith("#") and l.strip()]
hdr=lines[0].rstrip("\n").split("\t")
t=pd.read_csv(io.StringIO("".join(lines[3:])),sep="\t",names=hdr,na_values=[""," "],skipinitialspace=True)
for c in ["GLAT","SGLON","SGLAT","Ksmag","Dist","VLS"]: t[c]=pd.to_numeric(t[c],errors="coerce")
t["D"]=np.where(t.Dist.notna(),t.Dist,t.VLS/73.0); t=t[(t.D>0.5)&t.Ksmag.notna()]
G=4.30091e-6; A0=1.132e-10*3.0857e19/1e6; rho_c=0.120*2.775e11
Ms=0.6*10**(-0.4*(t.Ksmag-5*np.log10(t.D*1e5)-3.28)); fg=10**(-0.6*(np.log10(Ms)-9.5)); Vf=(G*Ms*(1+fg)*A0)**0.25
lon,lat=np.radians(t.SGLON),np.radians(t.SGLAT)
XYZ=np.c_[np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)]*t.D.values[:,None]*1e3
Ms,Vf,D,absb=Ms.values,Vf.values,t.D.values,np.abs(t.GLAT.values)
rng=np.random.default_rng(2)
def phi(lm):
    M=10**(lm-10.66); return np.log(10)*np.exp(-M)*M*(3.96e-3*M**-0.35+0.79e-3*M**-1.47)  # Baldry 2012
def vf_of(lm):
    fg=10**(-0.6*(lm-9.5)); return (G*10**lm*(1+fg)*A0)**0.25
def fvals(Dmax,mev,env,K=300):
    rf=(320 if mev==3 else 460)*(Vf/300)**-0.5; R=np.maximum(rf,1000.0) if env else rf
    Mlim=0.6*10**(-0.4*(11.75-5*np.log10(Dmax*1e5)-3.28))
    sel=(Ms>=Mlim)&(D<=Dmax+2); P=XYZ[sel]; V=Vf[sel]; Rs=R[sel]; inreg=((D<=Dmax)&(absb>10))[sel]
    tree=cKDTree(P); Rmax=Rs.max(); f=np.full(sel.sum(),np.nan)
    for i in np.where(inreg)[0]:
        r=rng.uniform(0,Rs[i],K); u=rng.normal(size=(K,3)); u/=np.linalg.norm(u,axis=1)[:,None]
        pts=P[i]+r[:,None]*u; nb=[j for j in tree.query_ball_point(P[i],Rs[i]+Rmax) if j!=i]
        dom=np.ones(K,bool)
        if nb:
            dj=np.linalg.norm(pts[:,None,:]-P[nb][None,:,:],axis=2); cov=dj<Rs[nb][None,:]
            dom=V[i]**2/r**2>=np.where(cov,V[nb][None,:]**2/np.maximum(dj,1e-3)**2,0).max(axis=1)
        f[i]=dom.mean()
    return np.log10(Ms[sel][inreg]),f[inreg]
for mev in (3,2.5):
    for env in (False,True):
        lm10,f10=fvals(10,mev,env); lm30,f30=fvals(30,mev,env); bins=np.arange(8.0,11.8,0.5); fb=[]
        for lo in bins:
            src=(lm10,f10) if lo<9.5 else (lm30,f30); m=(src[0]>=lo)&(src[0]<lo+0.5)
            fb.append(np.nanmean(src[1][m]) if m.sum()>=5 else np.nan)
        fb=pd.Series(fb).ffill().bfill().values
        def Mdem(lm):
            v=vf_of(lm); rf=(320 if mev==3 else 460)*(v/300)**-0.5; R=max(rf,1000.0) if env else rf; return v**2*R/G
        fofm=lambda lm: fb[min(int((lm-8.0)//0.5),len(fb)-1)]
        naive=quad(lambda lm: phi(lm)*Mdem(lm),8,12.3,limit=200)[0]/rho_c
        shared=quad(lambda lm: phi(lm)*Mdem(lm)*fofm(lm),8,12.3,limit=200)[0]/rho_c
        print(f"{mev} eV, enveloppe={env} : naïf {naive:.2f} Ωc, partagé {shared:.2f} Ωc ; f par tranche {np.round(fb,2)}")
