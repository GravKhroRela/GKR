# E 1279 — GL-B sur SPARC, méthode de 1092 (e1092c/d) ; loi, n = 0 et n = 2 repris de e1092c.json et e1092d.json
import sys, os, json, runpy, ctypes, time
import numpy as np
from scipy.optimize import minimize
from scipy.stats import spearmanr
from multiprocessing import Pool
H="/home/claude/dossiers/1279_cohesion_gap/E/"; C92="/home/claude/gkr/computations/1092_stiffening_cohesion/E/"
SP="/home/claude/gkr/data/sparc"; argv=sys.argv; sys.argv=["x",SP]
L=runpy.run_path("/home/claude/gkr/computations/1087_cohesion_vs_mond/E/e1087.py",run_name="lib")
sys.argv=argv
lib=ctypes.CDLL(H+"libglb.so"); dp=np.ctypeslib.ndpointer(float)
lib.solve_glb.argtypes=[ctypes.c_double,ctypes.c_int,dp,dp,ctypes.c_double,ctypes.c_int,ctypes.c_double,ctypes.c_double,dp,ctypes.POINTER(ctypes.c_double)]
a0=1.132e-10*3.0857e19/1e6
TAB={}
for line in open(SP+"/SPARC_Lelli2016c.mrt",encoding="latin-1"):
    t=line.split()
    if len(t)>=18 and t[1].isdigit():
        try: TAB[t[0]]=dict(D=float(t[2]),eD=float(t[3]),i=float(t[5]),ei=float(t[6]))
        except ValueError: pass
def solve(r,g,k,N=300,fac=2.,start=1.):
    q=np.zeros(len(r)); E=ctypes.c_double(); it=lib.solve_glb(a0,len(r),np.ascontiguousarray(r),np.ascontiguousarray(g),k,N,fac,start,q,ctypes.byref(E)); return q,it,E.value
def chi2(par,g,k,T,N=300):
    lY,fD,inc=par
    if not(.2<fD<5 and 10<inc<90): return 1e12
    ud=.5*10**lY; r=g['r']*fD
    Vb=(np.abs(g['Vg'])*g['Vg']+ud*np.abs(g['Vd'])*g['Vd']+1.4*ud*np.abs(g['Vb'])*g['Vb'])*fD
    s=np.sin(np.radians(T['i']))/np.sin(np.radians(inc))
    gb=np.maximum(np.maximum(Vb,1e-4)/r,1e-8); q,it,_=solve(r,gb,k,N)
    if it<0: return 1e11
    Vm=np.sqrt(np.maximum((gb+q)*r,0))
    return float(np.sum(((g['Vo']-Vm/s)/g['eV'])**2))+(lY/.1)**2+((fD-1)*T['D']/max(T['eD'],1e-3))**2+((inc-T['i'])/max(T['ei'],1.))**2
K0S=[.03,.1,.3,1.,3.]
def fit(g):
    T=TAB[g['name']]; rows=[]
    for k in K0S:
        b=None
        for d in ((0,0,0),(.1,0,0),(-.1,.05,-2.)):
            z=minimize(chi2,np.array([0,1.,T['i']])+np.array(d),args=(g,k,T),method='Nelder-Mead',options=dict(xatol=1e-3,fatol=1e-2,maxiter=400))
            if b is None or z.fun<b.fun: b=z
        rows.append(dict(k0=k,chi2=float(b.fun),x=[float(v) for v in b.x]))
    best=None; lo,hi=-3.,np.log10(30.)
    f4=lambda p:1e12 if not lo<=p[3]<=hi else chi2(p[:3],g,10**p[3],T)
    for f in sorted(rows,key=lambda f:f['chi2'])[:2]:
        z=minimize(f4,np.array(f['x']+[np.log10(f['k0'])]),method='Nelder-Mead',options=dict(xatol=1e-3,fatol=1e-2,maxiter=800))
        if best is None or z.fun<best.fun: best=z
    return g['name'],dict(grid=rows,cont=dict(chi2=float(best.fun),lk=float(best.x[3]),x=[float(v) for v in best.x[:3]]))
if __name__=="__main__":
    out=[]
    def P(s): print(s,flush=True); out.append(str(s))
    # unicite et convergence
    sp=0; cv=0; bad=0
    for g in L['GALS']:
        Vb=np.abs(g['Vg'])*g['Vg']+.5*np.abs(g['Vd'])*g['Vd']+.7*np.abs(g['Vb'])*g['Vb']; gb=np.maximum(np.maximum(Vb,1e-4)/g['r'],1e-8)
        for k in (.1,3.):
            q=[solve(g['r'],gb,k,start=s) for s in (1.,.3,3.)]; bad+=sum(z[1]<0 for z in q)
            sp=max(sp,max(np.max(abs(z[0]-q[0][0])/a0) for z in q)); cv=max(cv,np.max(abs(np.sqrt(gb+solve(g['r'],gb,k,1200)[0])/np.sqrt(gb+q[0][0])-1)))
    P(f"Trois departs, 2 kappa, {len(L['GALS'])} galaxies : ecart max |dq|/a0 = {sp:.1e}, echecs {bad} ; N = 300 contre 1200 : ecart max sur V {cv:.1e}")
    t0=time.time()
    with Pool(2) as p: R=dict(p.imap_unordered(fit,L['GALS'],chunksize=1))
    json.dump(R,open(H+"e1279.json","w"),indent=1); P(f"ajustements : {len(R)} galaxies")
    D=json.load(open(C92+"e1092c.json")); G=D['galaxies']; nm=[n for n in G if n in R]; M=[tuple(m) for m in D['models']]
    law=np.array([G[n]['fits'][0]['chi2'] for n in nm]); cls=np.array([G[n]['cls'] for n in nm]); lM=np.array([G[n]['logMb'] for n in nm])
    def grid(n): return np.array([[G[x]['fits'][j]['chi2'] for j,m in enumerate(M) if m[1]==n and m[0]>0] for x in nm])
    X={"n=0":grid(0),"n=2":grid(2),"GL-B":np.array([[f['chi2'] for f in R[x]['grid']] for x in nm])}
    best={}
    P(f"{len(nm)} galaxies ; chi2 loi = {law.sum():.1f} ; dchi2 par kappa {K0S}")
    for a,c in X.items():
        d=c.sum(0)-law.sum(); j=int(np.argmin(d)); best[a]=c[:,j]; e=c[:,j]-law
        P(f"  {a:5s} "+" ".join(f"{v:+9.1f}" for v in d)+f" | meilleur k={K0S[j]} : naines {e[cls=='dwarf'].sum():+.1f}, LSB {e[cls=='LSB'].sum():+.1f}, HSB {e[cls=='HSB'].sum():+.1f}")
    rng=np.random.default_rng(1279); I=rng.integers(0,len(nm),(10000,len(nm)))
    for a,b in (("GL-B","n=0"),("GL-B","n=2"),("n=2","n=0")):
        e=best[a]-best[b]; B=e[I].sum(1); P(f"  {a} - {b} : {e.sum():+.1f} ; pire dans {100*np.mean(B>0):.1f} % des tirages ; 16-84 % [{np.percentile(B,16):+.0f}, {np.percentile(B,84):+.0f}] ; mieux/pire de plus de 4 : {(e<-4).sum()}/{(e>4).sum()}")
        o=np.argsort(e); P("     extremes : "+", ".join(f"{nm[i]} {e[i]:+.0f}" for i in list(o[:4])+list(o[-4:])))
    Dd=json.load(open(C92+"e1092d.json"))
    Q={"n=0":(np.array([Dd['0'][x]['chi2'] for x in nm]),np.array([Dd['0'][x]['lk'] for x in nm])),"n=2":(np.array([Dd['2'][x]['chi2'] for x in nm]),np.array([Dd['2'][x]['lk'] for x in nm])),
       "GL-B":(np.array([R[x]['cont']['chi2'] for x in nm]),np.array([R[x]['cont']['lk'] for x in nm]))}
    for a,(c,lk) in Q.items():
        s=c-law<-4; rho,p_=spearmanr(lM[s],lk[s]); i=np.where(s)[0]
        bs=[spearmanr(lM[z],lk[z])[0] for z in (rng.choice(i,len(i)) for _ in range(2000))]
        P(f"  kappa libre {a:5s} : dchi2 {np.sum(c-law):+.1f} ; N={s.sum()} ; rho={rho:.3f} (p={p_:.2g}) [{np.percentile(bs,16):.2f},{np.percentile(bs,84):.2f}] ; naines rho={spearmanr(lM[s&(cls=='dwarf')],lk[s&(cls=='dwarf')])[0]:.2f}, HSB {spearmanr(lM[s&(cls=='HSB')],lk[s&(cls=='HSB')])[0]:.2f} ; k 16/50/84 = {np.round(10**np.percentile(lk[s],[16,50,84]),3)} ; a 30 : {(lk[s]>np.log10(30)-.02).sum()}")
    P(f"duree {time.time()-t0:.0f} s"); open(H+"e1279_out.txt","w").write("\n".join(out)+"\n")
