import sys; sys.path.insert(0,'computations/843_gauss_edge/V')
import numpy as np
from v843 import *
L, D = load_sparc()
mins=[]; at_last=[]
for nm, d in D.items():
    r = d[:,0]; Mb = (vb2(d)*1e6*r*KPC/G/MS)[-1]
    H = halo_Ms(0.5*L[nm]*1e9); RG, info = R_G(Mb, H)
    if np.isnan(RG):
        rr = np.geomspace(1.0,1e4,4000)*KPC
        q = M_loi(rr,Mb)/(Mb*MS+H.M(rr))
        ql = M_loi(np.array([r[-1]*KPC]),Mb)[0]/(Mb*MS+H.M(np.array([r[-1]*KPC]))[0])
        mins.append((q.min(), nm, rr[q.argmin()]/H.R200, ql, np.log10(Mb), np.log10(0.5*L[nm]*1e9)))
mins.sort()
q=np.array([m[0] for m in mins])
print(f"galaxies without edge : {len(mins)} ; min over [1 kpc ; 10 Mpc] of (M_ph/M_real) : min {q.min():.4f} median {np.median(q):.4f} max {q.max():.4f}")
print(" fraction with min ratio < 1.05 :", (q<1.05).sum(), "; < 1,10 :", (q<1.10).sum())
for m in mins[:5]+mins[-5:]:
    print(f"  {m[1]:12s} min ratio {m[0]:.4f} a {m[2]:.3f} R200 ; ratio at the last point {m[3]:.3f} ; logMb {m[4]:.2f} logM* {m[5]:.2f} (Mb/M* = {10**(m[4]-m[5]):.2f})")
# sensitivity test : M_b = 1.3 M* for SPARC (convention 838)
nin=ntot=nob=nobp=0
for nm, d in D.items():
    r=d[:,0]; Ms=0.5*L[nm]*1e9; Mb=1.3*Ms; H=halo_Ms(Ms); RG,info=R_G(Mb,H)
    ntot+=len(r)
    if np.isnan(RG): nob+=1; nobp+=len(r); nin+=len(r)
    else: nin+=(r*KPC<=RG).sum()
print(f"variant M_b = 1.3 M* : inside (edgeless counted inside) {100*nin/ntot:.2f} % ; edgeless : {nob} gal., {nobp} pts ; strict {100*(nin-nobp)/ntot:.2f} %")
