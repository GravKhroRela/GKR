"""Q1 detail: V_iso/V_law vs r, with sigma at TF value and with sigma free (2-parameter best fit)."""
import numpy as np, warnings; warnings.filterwarnings('ignore')
src = open('v1116.py').read().split('# ---------------------------------------------------------------- Q1')[0]
exec(src)
exec(open('v1116.py').read().split('print("\\n=== Q1')[1].split('for Mb, ar in')[0].split('\n',1)[1])
from fitgrid import gridmin
for Mb, ar in [(5e10,0.25),(5e10,1.0),(1e9,0.5),(1e9,2.0)]:
    rM=np.sqrt(G*Mb/a0); a=ar*rM; Vf=(G*Mb*a0)**0.25
    r=np.geomspace(0.05*rM,30*rM,120); Vl,ql,gb=law_curve(Mb,a,r)
    def fit(sig2):
        c=lambda l:(lambda o:1e9 if o is None else np.sqrt(np.mean(np.log(o[0]/Vl)**2)))(isotherm(Mb,a,l,sig2,r,'none'))
        return gridmin(c,np.log(1e3),np.log(1e12),24)
    best=None
    for f in np.linspace(0.7,1.3,13):
        R=fit(f*Vf**2/2)
        if best is None or R.fun<best[1].fun: best=(f,R)
    R0=fit(Vf**2/2)
    V0,_=isotherm(Mb,a,R0.x,Vf**2/2,r,'none'); V1,_=isotherm(Mb,a,best[1].x,best[0]*Vf**2/2,r,'none')
    idx=[np.argmin(abs(r/rM-x)) for x in [0.1,0.3,1,3,10,30]]
    print(f"Mb={Mb:.0e} a/rM={ar}: TF sigma rms={R0.fun:.3f}; free sigma: sigma^2/(Vf^2/2)={best[0]:.2f} rms={best[1].fun:.3f}")
    print("   r/rM      :"+"".join(f"{x:7.1f}" for x in [0.1,0.3,1,3,10,30]))
    print("   Viso/Vlaw TF  :"+"".join(f"{V0[i]/Vl[i]:7.3f}" for i in idx))
    print("   Viso/Vlaw free:"+"".join(f"{V1[i]/Vl[i]:7.3f}" for i in idx))
