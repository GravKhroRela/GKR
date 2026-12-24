"""1298 — a0 = cH0/6 : H0 tiré de SPARC avec la loi de la GKR, selon la méthode de distance.
Usage : python e1298_H0_par_a0_SPARC.py dossier_sparc  (SPARC_Lelli2016c.mrt + Rotmod_LTG.zip, non versionnés)
Loi : (g-gb)(2g-gb)^2 = a0 gb (4g-3gb). Flux de Hubble : distances SPARC (H0=73) recalculées, g_obs ∝ H0/73, g_b inchangé.
"""
import sys, numpy as np, pandas as pd, zipfile, io, os
from scipy.optimize import minimize_scalar, brentq
c=sys.argv[1].rstrip("/")+"/"
L=open(c+"SPARC_Lelli2016c.mrt").read().splitlines(); start=[i for i,l in enumerate(L) if l.startswith("-----")][-1]+1
rows=[dict(name=p[0],fD=int(p[4]),inc=float(p[5]),L36=float(p[7]),MHI=float(p[13]),Q=int(p[17])) for p in (l.split() for l in L[start:]) if len(p)>=18]
S=pd.DataFrame(rows); z=zipfile.ZipFile(c+"Rotmod_LTG.zip")
data={os.path.basename(n)[:-11]:np.loadtxt(io.StringIO(z.read(n).decode()),comments="#") for n in z.namelist() if n.endswith("_rotmod.dat")}
S=S[(S.Q<=2)&(S.inc>=30)&S.name.isin(data)].copy(); S["fgas"]=1.33*S.MHI/(1.33*S.MHI+0.5*S.L36)
kpc=3.0857e19; a0_of=lambda H0: 2.998e8*H0/3.0857e19/6
def pts(nm,Yd=0.5,Yb=0.7):
    a=data[nm]; R,V,eV,Vg,Vd,Vb=a[:,0],a[:,1],a[:,2],a[:,3],a[:,4],a[:,5]
    Vb2=np.abs(Vg)*Vg+Yd*np.abs(Vd)*Vd+Yb*np.abs(Vb)*Vb; go=(V*1e3)**2/(R*kpc); gb=Vb2*1e6/(R*kpc); ok=(gb>0)&(V>0)&(eV/V<0.1)
    return go[ok],gb[ok]
gg=np.vectorize(lambda gb,a0: brentq(lambda g:(g-gb)*(2*g-gb)**2-a0*gb*(4*g-3*gb),gb*(1+1e-12),gb+a0+2*np.sqrt(a0*gb)))
def fitH0(names,resc,P):
    go=np.concatenate([P[n][0] for n in names]); gb=np.concatenate([P[n][1] for n in names])
    return minimize_scalar(lambda H0: np.sum((np.log10(go*(H0/73 if resc else 1))-np.log10(gg(gb,a0_of(H0))))**2),bounds=(40,110),method="bounded").x
for Yd in (0.4,0.45,0.5,0.6):
    P={n:pts(n,Yd) for n in S.name}
    print(f"Υd={Yd}: primaires {fitH0(S[S.fD.isin([2,3,4,5])].name.values,False,P):.1f} | flux de Hubble {fitH0(S[S.fD==1].name.values,True,P):.1f}")
