import numpy as np
exec(open('e_880.py').read().split('res={}')[0])
GHx,GHw=np.polynomial.hermite_e.hermegauss(5); GHw=GHw/GHw.sum()
for SIG,FC in ((0.0,0.0),(0.2,0.0),(0.2,0.3),(0.3,0.3)):
    FCGM=FC; out={}
    for smp in ('All','LTG','ETG'):
        chi={'loi':0.0,'G':0.0,'LCDM':0.0}
        for k in range(4):
            pts=[(R,v[k]) for R,v in rows[smp] if v[k] is not None and R<=300]
            if not pts: continue
            Rs=np.array([p[0] for p in pts]); obs=np.array([p[1][0] for p in pts]); s2=np.array([p[1][1]**2+p[1][2]**2 for p in pts])
            g2=np.array([ge(R,BE[k])*R*3.0857e19/1e6 for R in Rs])
            V2={m:np.zeros(len(Rs)) for m in chi}
            for xg,wg in zip(GHx,GHw):
                DLOG=SIG*xg; mm=models(k)[0]
                for m in chi: V2[m]+=wg*np.array([G*mm[m](R)/R for R in Rs])
            DLOG=0.0
            for m in chi: chi[m]+=np.sum((obs-np.sqrt(V2[m]+g2))**2/s2)
        out[smp]=chi
    print(f"sigma={SIG} f_CGM={FC} : "+' | '.join(f"{s} G-loi {out[s]['G']-out[s]['loi']:+.1f} (LCDM {out[s]['LCDM']-out[s]['loi']:+.1f})" for s in out))
