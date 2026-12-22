# controle independant du solveur C : scipy solve_bvp sur les EDO d'Euler-Lagrange, bulbe+disque type Plummer
import sys; sys.path.insert(0,'/home/claude/dossiers/1279_cohesion_gap/V')
from v1279_sparc import *
from scipy.integrate import solve_bvp
def law(x): return np.array([L.law_q(v) for v in x])
b=1.5
for gamma,R in ((3.,60.),(.2,30.)):   # g_b/a0 = gamma*(r/b)/(1+r^2/b^2)^1.5
  gb=lambda r:gamma*(r/b)/(1+r*r/b/b)**1.5
  for kap in (.1,1.):
    for m in (1,2,3):
      sq=lambda q:np.sqrt(np.clip(1-q,1e-12,None))
      if m<3:
        # y=[p,p'] ; kap(p''+2p'/r-2p/r^2)=(V'-g) dq/dp
        def f(r,y):
            p=y[0]
            if m==1: s=sq(p);q=p;qp=1
            else: s=2/(p+np.sqrt(p*p+4));q=1-s*s;qp=2*s**3/(1+s*s)
            return np.array([y[1],(2*q*(1/s-1)-gb(r))*qp/kap-2*y[1]/r+2*p/r**2])
      else:
        # E-L en q : (r^2 D^2 q')'/r^2 = D D_q q'^2 + 2 D^2 q/r^2 + 2 q^2 D D_q/r^2 + (V'-g)/kap
        def f(r,y):
            q=y[0];s=sq(q);d=1/s+1/s**3-1;dq=.5*(s**-3+3*s**-5)
            return np.array([y[1],(-d*dq*y[1]**2+2*d*d*q/r**2+2*q*q*d*dq/r**2+(2*q*(1/s-1)-gb(r))/kap)/d**2-2*y[1]/r])
      e=1e-3; x=np.r_[np.linspace(e,.3,40),np.geomspace(.31,R,400)]
      for N in (400,1600):
        t=np.linspace(0,np.arcsinh(R/.1),N+1);X=.1*np.sinh(t);X[-1]=R
        qc,rc,E,_=solve(X,gb(X),m,kap)
        if N==400: q4=qc[::1],X
      p0=qc.copy()
      if m==2: p0=qc/np.sqrt(1-qc)
      y0=np.interp(x,X,p0); yR=p0[-1]
      so=solve_bvp(f,lambda a,c:np.array([a[0]-e*a[1],c[0]-yR]),x,np.array([y0,np.gradient(y0,x)]),tol=1e-8,max_nodes=200000)
      Y=so.sol(np.clip(X,e,R))[0]; qb=Y if m!=2 else Y*(2/(Y+np.sqrt(Y*Y+4)))
      Y4=so.sol(np.clip(q4[1],e,R))[0]; qb4=Y4 if m!=2 else Y4*(2/(Y4+np.sqrt(Y4*Y4+4)))
      print(f'gamma={gamma} kap={kap} m={m} bvp={so.status} ecart max |dq|/a0: N=400 {np.max(abs(q4[0]-qb4)[q4[1]>=e]):.2e}  N=1600 {np.max(abs(qc-qb)[X>=e]):.2e}  qmax {qc.max():.3f}')
