import numpy as np
exec(open('e_881.py').read().split("if __name__")[0])
GHx,GHw=np.polynomial.hermite_e.hermegauss(5); GHw=GHw/GHw.sum()
SIG=0.2; Rset=sorted({R for s in rows for R,v in rows[s] if R<=300})
def run(fc,beta,bfac=1.0):
    global FCGM,BETA,DLOG
    FCGM=fc; BETA=beta; V2={}
    for k in range(4):
        acc={m:np.zeros(len(Rset)) for m in ('law','G','LCDM')}
        for xg,wg in zip(GHx,GHw):
            DLOG=SIG*xg; mm=models(k)[0]
            for m in acc: acc[m]+=wg*np.array([G*mm[m](R)/R for R in Rset])
        DLOG=0.0
        g2=np.array([ge(R,BE[k]*bfac)*R*3.0857e19/1e6 for R in Rset])
        V2[k]={m:dict(zip(Rset,np.sqrt(acc[m]+g2))) for m in acc}
    out={}
    for smp in ('All','LTG','ETG'):
        cd={m:0.0 for m in ('law','G','LCDM')}; cf=dict(cd)
        for k in range(4):
            pts=[(R,v[k]) for R,v in rows[smp] if v[k] is not None]
            if not pts: continue
            C=covV(pts); sel=[i for i,p in enumerate(pts) if p[0]<=300]
            Ci=np.linalg.inv(C[np.ix_(sel,sel)]); obs=np.array([pts[i][1][0] for i in sel]); dg=np.diag(C)[sel]
            for m in cd:
                r=obs-np.array([V2[k][m][pts[i][0]] for i in sel]); cd[m]+=np.sum(r*r/dg); cf[m]+=r@Ci@r
        out[smp]=(cd,cf)
    return out
for fc,beta,bf in ((0.3,0.45,1),(0.3,0.35,1),(0.5,0.45,1),(0.5,0.35,1),(0.3,0.45,1.5)):
    o=run(fc,beta,bf)
    print(f"f={fc} beta={beta} be*{bf}: "+' | '.join(f"{s} cov G-law {o[s][1]['G']-o[s][1]['law']:+.1f} (diag {o[s][0]['G']-o[s][0]['law']:+.1f}; LCDM {o[s][1]['LCDM']-o[s][1]['law']:+.1f}; law chi2 {o[s][1]['law']:.1f})" for s in o),flush=True)
