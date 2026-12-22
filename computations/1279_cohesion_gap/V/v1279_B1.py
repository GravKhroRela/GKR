# V 1279 B1 : E[q]=int r^2[V(q)-g_b q + F(div q)], F'(D)=-H(D) ; strictement convexe ; relaxation de Newton (tridiagonale)
import numpy as np, time
from scipy.linalg import solve_banded
from scipy.special import zeta, gamma
from scipy.optimize import brentq
G=4.30091e-6; A0=1.132e-10*3.0856775814913673e19/1e6; h=6.62607015e-34; MS=1.98847e30/(3.0856775814913673e19)**3
m=3*1.602176634e-19/299792458.**2; Mc=4.2e13; R=935.61; Ms=3e11
z32=zeta(1.5); ZA=[zeta(1.5-k) for k in range(40)]; ZB=[zeta(.5-k) for k in range(40)]
def rhosat(sT): return z32*m**4*(np.sqrt(2*np.pi)*sT*1e3/h)**3/MS
def li(u,which):   # Li_{3/2} ou Li_{1/2} de e^-u
    Z=ZA if which else ZB; out=np.empty_like(u); a=u<1.5; x=u[a]
    s=gamma(-.5)*np.sqrt(x) if which else gamma(.5)/np.sqrt(np.maximum(x,1e-300)); t=np.ones_like(x)
    for k in range(40): s=s+Z[k]*t; t=t*(-x)/(k+1)
    out[a]=s; y=np.exp(-np.minimum(u[~a],700)); s=0*y; p=y.copy()
    for n in range(1,40): s+=p/n**(1.5 if which else .5); p=p*y
    out[~a]=s; return out
_t=np.concatenate([np.linspace(0,3,3001),np.linspace(3.01,26,3000)]); _L=li(_t**2,1)/z32  # table t=sqrt(u)
def u_of(x):       # inverse rho/rhosat=x<1
    x=np.clip(x,1e-250,1); t=np.interp(-np.log(x),-np.log(_L),_t); lx=np.log(x)
    for _ in range(6):
        u=t*t; f=np.log(li(u,1)/z32)-lx; d=-2*t*li(u,0)/li(u,1); d=np.where(t<1e-9,-2*np.sqrt(np.pi)/z32,d)
        t=np.maximum(t-f/d,0)
    return t*t
def solve(bP,sT,kap=.1,N=3000,rc=.05,q0=None):
    x=rc*np.sinh(np.linspace(0,np.arcsinh(R/rc),N+1)); x[-1]=R
    gb=G*Ms*x/(x*x+bP*bP)**1.5; rs=rhosat(sT); C=4*np.pi*G; vol=np.diff(x**3)/3; r2=x*x; wv=np.zeros(N+1); wv[1:-1]=r2[1:-1]*(x[2:]-x[:-2])/2
    qR=G*Mc/R**2; q=qR*x/R if q0 is None else np.interp(x,*q0); q[0]=0;q[-1]=qR
    def ev(q):
        a=np.abs(q)/A0; s=np.sqrt(1-a); V1=2*q*(1/s-1); V2=1/s+1/s**3-2
        F=r2*q; D=np.diff(F)/vol; rho=D/C; X=rho/rs; H=np.where(X<1,0,-C*kap*(rho-rs)); Hp=np.full_like(X,C*kap)
        k=X<1; u=u_of(X[k]); H[k]=sT**2*u+C*kap*(rs-rho[k]); Hp[k]+=sT**2/rs*z32/li(np.maximum(u,1e-300),0)  # -dH/drho
        gr=wv*(V1-gb); gr[1:-1]+=r2[1:-1]*(-H[:-1]+H[1:])
        return gr,wv*V2,Hp/C/vol,rho,H
    gr,V2,P,rho,H=ev(q)
    for it in range(500):
        dg=V2[1:-1]+r2[1:-1]**2*(P[:-1]+P[1:]); of=-r2[1:-2]*r2[2:-1]*P[1:-1]
        ab=np.zeros((3,N-1)); ab[1]=dg; ab[0,1:]=of; ab[2,:-1]=of
        dq=np.zeros(N+1); dq[1:-1]=solve_banded((1,1),ab,-gr[1:-1]); s0=gr@dq
        al=1.; dr=np.diff(r2*dq)/vol/C; neg=dr<0
        if neg.any(): al=min(1,.9*np.min(-rho[neg]/dr[neg]))
        al=min(al,.9*np.min((A0-np.abs(q[1:-1]))/(np.abs(dq[1:-1])+1e-300)))
        while al>1e-14:
            n=ev(q+al*dq); s=n[0]@dq
            if s<=0 or abs(s)<=.9*abs(s0) or np.max(np.abs(dq[1:-1])/(np.abs(q[1:-1])+1e-8))<1e-7: break
            al*=.5
        q=q+al*dq; gr,V2,P,rho,H=n
        if al==1 and np.max(np.abs(dq[1:-1])/(np.abs(q[1:-1])+1e-8))<1e-9: break
    X=rho/rs; mc=C*0+4*np.pi*rho*vol; k=X>=1
    # rayon du coeur : contigu au centre, interpolation lineaire de rho aux milieux de cellule
    rm=.5*(x[1:]+x[:-1]); nc=int(np.argmin(k)) if not k.all() else N
    rcore=0. if nc==0 else rm[nc-1]+(rm[nc]-rm[nc-1])*np.clip((X[nc-1]-1)/(X[nc-1]-X[nc]),0,1)
    w=(rcore**3-x[max(nc-1,0)]**3)/3/vol[max(nc-1,0)] if nc else 0
    Mcore=np.interp(rcore,x,r2*q/G); Mex=4*np.pi*np.sum((np.maximum(rho-rs,0)*vol))
    return dict(x=x,q=q,rho=rho,H=H,X0=X[0],Xw=X[-1],H0=H[0],rc=rcore,Mcore=Mcore,Mex=Mex,Mcond=Mex,it=it,rs=rs,gb=gb,out=k[nc:].any(),sN=rm)
if __name__=='__main__':
    print('m kg',m,'rhosat(311) Msun/kpc3',rhosat(311.),'M_R(3e5 K..)')
    x=np.array([1e-6,.01,.3,1.,1.49,1.51,4.]); print('Li3/2',li(x,1),'inv',u_of(li(x,1)/z32)-x)
    for bP in (10.,20.):
        q0=None
        for sT in (400.,360.,330.,320.,311.,300.,280.):
            t=time.time(); a=solve(bP,sT,q0=q0); q0=(a['x'],a['q'])
            print(bP,sT,'it',a['it'],'rho0/rs %.5f rho_paroi/rs %.4f rc %.4f kpc Mcoeur %.4e Mcondense(>sat) %.4e'%(a['X0'],a['Xw'],a['rc'],a['Mcore'],a['Mex']),'hors coeur',a['out'],'%.2fs'%(time.time()-t),flush=True)
