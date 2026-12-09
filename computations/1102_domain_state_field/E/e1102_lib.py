# E 1102 library: radial state-field u(r) for one domain with u=0 at the domain edge.
import numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.linalg import eigh
G=4.30091e-6                      # kpc (km/s)^2 / Msun
a0=1.132e-10*3.0857e19/1e6        # (km/s)^2/kpc
ss=248.; rhoc=33.2                # km/s ; mean charge density Msun/kpc^3
D=25.1*rhoc*ss**2
def U1(q):
    q=np.minimum(q,0.999*a0); s=np.sqrt(1-q/a0); return q**2/(4*np.pi*G)*(4*(2+s)/(3*(1+s)**2)-0.5)
def Aof(rho,q): return U1(q)+q**2/(8*np.pi*G)-rho*ss**2+D
lam=lambda u:np.sin(np.pi*u/2)**2; dlam=lambda u:np.pi/2*np.sin(np.pi*u)
class Obj:
    def __init__(s,r,rho,q):
        s.r=r; s.A=Aof(rho,q); s.B=q**2/(8*np.pi*G)
        rm=0.5*(r[1:]+r[:-1]); s.dr=np.diff(r); s.wm=4*np.pi*rm**2/s.dr
        w=np.zeros_like(r); w[1:]+=0.5*s.dr; w[:-1]+=0.5*s.dr; s.w=4*np.pi*r**2*w
        n=len(r)-1; L=np.zeros((n,n))
        for j in range(len(s.wm)):
            a,b=j,j+1; L[a,a]+=s.wm[j]
            if b<n: L[b,b]+=s.wm[j]; L[a,b]-=s.wm[j]; L[b,a]-=s.wm[j]
        s.L=L; s.M=np.diag(s.w[:-1]*s.A[:-1]*np.pi**2/2)
    def Ksp(s):   # largest K for which u=0 is linearly unstable
        ev=eigh(-s.M,s.L,eigvals_only=True); return max(ev.max(),0.)
    def F(s,ui,K):
        u=np.append(ui,0.); du=np.diff(u); Lm=lam(u)
        f=0.5*K*np.sum(s.wm*du**2)+np.sum(s.w*(s.A*Lm-s.B*Lm**2))
        g=np.zeros_like(u); g[:-1]-=K*s.wm*du; g[1:]+=K*s.wm*du
        g+=s.w*(s.A-2*s.B*Lm)*dlam(u); return f,g[:-1]
    def Fmin(s,K,u0=None):
        n=len(s.r)-1; x0=np.ones(n)*0.999 if u0 is None else u0
        res=minimize(s.F,x0,args=(K,),jac=True,method='L-BFGS-B',bounds=[(0,1)]*n,options=dict(maxiter=3000))
        return res.fun,np.append(res.x,0.)
def cored(Vi2,rc,r):
    rho0=Vi2/(4*np.pi*G*rc**2); x=r/rc; rho=rho0/(1+x**2); M=4*np.pi*rho0*rc**3*(x-np.arctan(x)); return rho,G*M/r**2,M
def dwarf(sig,rh_pc,edge,rp=None,Vh=200.,N=120):
    rc=rh_pc/1000.; x=4/3; Vi2=3*sig**2*x/(x-np.arctan(x))
    if edge=='jacobi':
        R=rc
        for _ in range(300):
            M=cored(Vi2,rc,np.array([R]))[2][0]; R=(G*M*rp**2/(2*Vh**2))**(1/3)
    else: R=np.sqrt(Vi2/(4*np.pi*G*12.55*rhoc))
    r=np.geomspace(rc*1e-3,R,N); rho,q,_=cored(Vi2,rc,r); return Obj(r,rho,q),R,np.sqrt(Vi2)
def sparc_obj(path,N=120,Yd=0.5,Yb=0.7):
    d=np.loadtxt(path); r,Vo,Vg,Vd,Vb=d[:,0],d[:,1],d[:,3],d[:,4],d[:,5]
    Vbar2=Vg*np.abs(Vg)+Yd*Vd**2+Yb*Vb**2; Vph2=np.clip(Vo**2-Vbar2,0,None)
    M=np.maximum.accumulate(r*Vph2/G)
    Vl2=max(Vph2[-3:].mean(),1.)
    R=np.sqrt(Vl2/(4*np.pi*G*12.55*rhoc)); R=max(R,r[-1]*1.5)
    rg=np.geomspace(r[0]*0.3,R,N)
    Mg=np.where(rg<=r[-1],np.interp(rg,r,M,left=0),M[-1]+Vl2*(rg-r[-1])/G)
    Mg[rg<r[0]]=M[0]*(rg[rg<r[0]]/r[0])**3
    Mg=np.maximum.accumulate(Mg)
    rho=np.gradient(Mg,rg)/(4*np.pi*rg**2); rho=np.maximum(rho,1e-30); q=G*Mg/rg**2
    return Obj(rg,rho,q),r
