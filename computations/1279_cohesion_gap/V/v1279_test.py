import sys,time; sys.path.insert(0,'/home/claude/dossiers/1279_cohesion_gap/V')
from v1279_sparc import *
gs=galaxies(); print(len(gs),sum(g['n'] for g in gs), 'points ; ei=0:',sum(g['ei']==0 for g in gs),'sD max',max(g['sD'] for g in gs))
# solution lineaire connue : loi
for g in (1e-4,1.,50.): q=L.law_q(g); print(g,q,2*q*((1-q)**-.5-1)-g)
bad=0;t=time.time()
for m in (1,2,3):
    for kap in (.03,.3,3.):
        its=[];rm=0
        for g in gs:
            gb=g['Gg']+.5*g['Gs']; q,rc,E,res=solve(g['x'],gb,m,kap); its.append(rc); rm=max(rm,res)
            if rc<0: print('echec',m,kap,g['name'],rc)
        print(m,kap,'iter moy',np.mean(its),max(its),'resid',rm)
print('t/solve ms',(time.time()-t)/9/len(gs)*1e3)
for nme in ('NGC2403','NGC3198','DDO154'):
    g=[a for a in gs if a['name']==nme][0]
    t=time.time(); print(nme,[ (round(fit(g,m,k)[0],3),fit(g,m,k)[3]) for m,k in ((0,0),(1,.3),(2,.3),(3,.3))],time.time()-t)
