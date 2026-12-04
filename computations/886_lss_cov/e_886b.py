import numpy as np
src=open('computations/881_lensing_cov_cgm/V/v_881.py').read()
exec(src.split('# --- spectre')[0]); exec('def cov'+src.split('def cov')[1].split('# --- computation')[0])
for s in ('All','LTG','ETG'):
    tot=0; n=0; nb=0
    for k in range(4):
        p=[(R,b[k]) for R,b in D[s] if b[k] is not None]
        if len(p)<2: continue
        R=np.array([q[0] for q in p]); V=np.array([q[1][0] for q in p]); sV=np.array([q[1][1] for q in p]); sy=np.array([q[1][2] for q in p])
        C=cov(R,V,sV,sy); m=R<=300; Ci=np.linalg.inv(C[np.ix_(m,m)]); v=V[m]; o=np.ones(m.sum())
        c=(o@Ci@v)/(o@Ci@o); r=v-c; tot+=r@Ci@r; n+=m.sum(); nb+=1
    print(f"{s}: flat chi2 = {tot:.1f} for {n} points, {n-nb} ddl -> {tot/(n-nb):.2f} per dof")
