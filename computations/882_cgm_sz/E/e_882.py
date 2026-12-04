import numpy as np, sys
exec(open('computations/881_lensing_cov_cgm/E/e_881b.py').read().split('def run')[0])
FL=[float(a) for a in sys.argv[1:5]]; BETA=0.45; bf=1.0; fcg=FL
V2={}
for k in range(4):
    FCGM=FL[k]
    acc={m:np.zeros(len(Rset)) for m in ('law','G','LCDM')}
    for xg,wg in zip(GHx,GHw):
        DLOG=SIG*xg; mm=models(k)[0]
        for m in acc: acc[m]+=wg*np.array([G*mm[m](R)/R for R in Rset])
    DLOG=0.0
    g2=np.array([ge(R,BE[k]*bf)*R*3.0857e19/1e6 for R in Rset])
    V2[k]={m:dict(zip(Rset,np.sqrt(acc[m]+g2))) for m in acc}
if k==3: print('chk bin0 G',[round(V2[0]['G'][R]) for R in Rset])
line=[]
for smp in ('All','LTG','ETG'):
    cd={m:0.0 for m in ('law','G','LCDM')}; cf=dict(cd)
    for k in range(4):
        pts=[(R,v[k]) for R,v in rows[smp] if v[k] is not None]
        if not pts: continue
        C=covV(pts); sel=[i for i,p in enumerate(pts) if p[0]<=300]
        Ci=np.linalg.inv(C[np.ix_(sel,sel)]); obs=np.array([pts[i][1][0] for i in sel]); dg=np.diag(C)[sel]
        for m in cd:
            r=obs-np.array([V2[k][m][pts[i][0]] for i in sel]); cd[m]+=np.sum(r*r/dg); cf[m]+=r@Ci@r
    line.append(f"{smp} cov G-law {cf['G']-cf['law']:+.1f} (diag {cd['G']-cd['law']:+.1f}; LCDM-law cov {cf['LCDM']-cf['law']:+.1f}; chi2 law cov {cf['law']:.1f})")
print(f"f={fcg} beta={BETA} be*{bf}: "+' | '.join(line))
