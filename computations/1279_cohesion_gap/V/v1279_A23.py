import sys,time; N=int(globals().get('NGRID',400)); sys.path.insert(0,'/home/claude/dossiers/1279_cohesion_gap/V')
from v1279_sparc import *
gs=galaxies(N); K=[.03,.1,.3,1.,3.]; t0=time.time(); res=[]
for ig,g in enumerate(gs):
    o=dict(name=g['name'],n=g['n'],Mb=g['Mb'])
    def best(m,k,sts):
        b=None
        for s in sts:
            c=fit(g,m,k,0,s)
            if c[0]>=0 and (b is None or c[0]<b[0]): b=c
        return b
    i0=g['inc']; S0=[[0,1,i0,0]]
    law=best(0,0,S0+[[-1,1,i0,0],[.7,1,i0,0],[0,1.2,min(i0+5,90),0]]); o['law']=law[0]; o['law_th']=law[1].tolist()
    for m in (1,2,3):
        prev=law[1].tolist(); cs=[];cd=[];ths=[]
        for k in K:
            b=best(m,k,[prev]+S0+[[-1,1,i0,0]]); prev=b[1].tolist(); cs.append(b[0]);cd.append(b[2]);ths.append(prev)
        # passe retour : redemarrage depuis le voisin de kappa superieur
        for j in range(len(K)-2,-1,-1):
            b=fit(g,m,K[j],0,ths[j+1])
            if 0<=b[0]<cs[j]-1e-6: cs[j],cd[j],ths[j]=b[0],b[2],b[1].tolist()
        # kappa libre : balayage puis LM a 4 parametres depuis les 3 meilleurs minima
        lk=np.linspace(-3,np.log10(30),19); sc=[]; prev=law[1].tolist()
        for l in lk:
            b=best(m,10**l,[prev]+S0); prev=b[1].tolist(); sc.append((b[0],prev))
        c=np.array([a[0] for a in sc]); mins=[j for j in range(19) if (j==0 or c[j]<=c[j-1]) and (j==18 or c[j]<=c[j+1])]
        mins=sorted(mins,key=lambda j:c[j])[:3]; fb=None
        for j in mins:
            th=list(sc[j][1]);th[3]=lk[j]; b=fit(g,m,0,1,th)
            if b[0]>=0 and (fb is None or b[0]<fb[0]): fb=b
        o[str(m)]=dict(chi=cs,chid=cd,th=ths,scan=c.tolist(),free=fb[0],freeth=fb[1].tolist())
    res.append(o)
    if ig%25==0: print(ig,g['name'],round(time.time()-t0),flush=True)
json.dump(dict(N=N,K=K,res=res),open(V+f'v1279_A23_N{N}.json','w')); print('fini',time.time()-t0)
