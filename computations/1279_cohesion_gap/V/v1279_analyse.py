import sys; sys.path.insert(0,'/home/claude/dossiers/1279_cohesion_gap/V')
from v1279_sparc import *
from scipy.stats import spearmanr
def run(N,verbose=1):
    d=json.load(open(V+f'v1279_A23_N{N}.json')); R=d['res']; K=np.array(d['K']); nm={1:'n=0',2:'GL-B',3:'n=2'}
    law=np.array([o['law'] for o in R]); Mb=np.array([o['Mb'] for o in R]); npt=np.array([o['n'] for o in R])
    C={m:np.array([o[str(m)]['chi'] for o in R]) for m in nm}; Cd={m:np.array([o[str(m)]['chid'] for o in R]) for m in nm}
    SC={m:np.array([o[str(m)]['scan'] for o in R]) for m in nm}; F={m:np.array([o[str(m)]['free'] for o in R]) for m in nm}
    LK={m:np.array([o[str(m)]['freeth'][3] for o in R]) for m in nm}; lk=np.linspace(-3,np.log10(30),19)
    print(f'===== N={N} : {len(R)} galaxies, {npt.sum()} points ; loi seule chi2 = {law.sum():.1f}')
    for m in nm:
        T=C[m].sum(0); j=T.argmin(); S=SC[m].sum(0); js=S.argmin(); p=np.polyfit(lk[js-1:js+2],S[js-1:js+2],2); x=-p[1]/2/p[0]
        print(nm[m],'chi2(kappa)=',np.round(T,1),'| sans a priori',np.round(Cd[m].sum(0),1),'| meilleur',K[j],'| continu kappa=%.3f chi2=%.1f'%(10**x,np.polyval(p,x)),'| kappa libre total %.1f'%F[m].sum())
    rng=np.random.default_rng(1279); W=rng.multinomial(len(R),np.ones(len(R))/len(R),size=20000)
    def cmp(a,b,msk=None,tag=''):
        w=W if msk is None else rng.multinomial(msk.sum(),np.ones(msk.sum())/msk.sum(),size=20000); ca,cb=(C[a],C[b]) if msk is None else (C[a][msk],C[b][msk])
        A=w@ca;B=w@cb; D=A.min(1)-B.min(1); f=A[:,ca.sum(0).argmin()]-B[:,cb.sum(0).argmin()]
        dg=ca[:,ca.sum(0).argmin()]-cb[:,cb.sum(0).argmin()]; o=np.argsort(dg)
        print(f'{tag}{nm[a]} - {nm[b]}: Dchi2={ca.sum(0).min()-cb.sum(0).min():.1f}, pire dans {100*np.mean(D>0):.1f} % des tirages (kappa reoptimise), {100*np.mean(f>0):.1f} % (kappa fixe); IC68 [{np.percentile(D,16):.0f},{np.percentile(D,84):.0f}]; galaxies meilleures {np.sum(dg<-1)}, pires {np.sum(dg>1)}; somme sans les 5 gains et 5 pertes extremes {dg[o[5:-5]].sum():.1f}')
        nam=np.array([q['name'] for q in R]); nam=nam if msk is None else nam[msk]
        if not tag: print('   extremes:',[(nam[i],round(dg[i],1)) for i in np.r_[o[:5],o[-5:]]])
    cmp(2,1);cmp(2,3);cmp(3,1)
    for t in (5,6,8): 
        k=npt>=t; cmp(2,1,k,f'[>= {t} points, {k.sum()} gal.] '); cmp(2,3,k,f'[>= {t} points] ')
    ng=[o['name']!='NGC2403' for o in R]; 
    for m in nm:
        g=law-F[m]; s=g>4; r=spearmanr(LK[m][s],np.log10(Mb[s])); it=s&(LK[m]>-2.99)&(LK[m]<1.47)
        rb=[]; idx=np.where(s)[0]
        for _ in range(4000):
            z=rng.choice(idx,len(idx)); rb.append(spearmanr(LK[m][z],Mb[z])[0])
        ri=spearmanr(LK[m][it],Mb[it]); r9=spearmanr(LK[m][law-F[m]>9],Mb[law-F[m]>9])
        print(f'A3 {nm[m]}: {s.sum()} galaxies a gain>4 ; rho={r[0]:.3f} (p={r[1]:.1e}), erreur bootstrap {np.std(rb):.3f}, IC95 [{np.percentile(rb,2.5):.2f},{np.percentile(rb,97.5):.2f}] ; aux bornes {s.sum()-it.sum()} ; hors bornes rho={ri[0]:.3f}; gain>9: rho={r9[0]:.3f} (n={np.sum(g>9)}) ; mediane log k={np.median(LK[m][s]):.2f}, dispersion {np.std(LK[m][s]):.2f}; pente dlogk/dlogMb={np.polyfit(np.log10(Mb[s]),LK[m][s],1)[0]:.3f}')
    cs=(law-F[1]>4)&(law-F[2]>4)&(law-F[3]>4); print('echantillon commun',cs.sum(),{nm[m]:round(spearmanr(LK[m][cs],Mb[cs])[0],3) for m in nm})
    return R
R=run(int(globals().get('NG',400)))
# unicite numerique de GL-B : departs multiples + critere de comparaison g_b>=0.75 V'(q) la ou s<0.7007
gs=galaxies(400); mx=0;viol=0;fail=0;tot=0;mxs=0
for g,o in zip(gs,R):
  for j,k in enumerate((.03,.1,.3,1.,3.)):
    th=o['2']['th'][j]; gb=g['Gg']+.5*np.exp(th[0])*g['Gs']; ke=k/th[1]**2
    q0,rc,E0,_=solve(g['x'],gb,2,ke); q0=q0.copy()
    for ini in (1e-3,.1,.5,2.,10.,100.):
        q,rc,E,_=solve(g['x'],gb,2,ke,ini); fail+=rc<0; tot+=1
        if rc>=0: mx=max(mx,abs(q-q0).max())
    a=abs(q0);s=np.sqrt(1-a);V1=2*q0*(1/s-1); b=(s<.7007)&(gb<.75*V1); b[-1]=False; viol+=b.any()
print('GL-B unicite:',tot,'departs, echecs',fail,'ecart max |dq|/a0',mx,'; equilibres ou le critere suffisant est viole',viol,'sur',5*len(gs))
# temoin du test d unicite : nombre d iterations selon le depart (doit varier)
g=[a for a in gs if a['name']=='NGC2403'][0]; gb=g['Gg']+.5*g['Gs']
print('iterations par depart (NGC2403, kappa 0.3):',[solve(g['x'],gb,2,.3,i)[1] for i in (1e-3,.1,.5,1.,2.,10.,100.)])
