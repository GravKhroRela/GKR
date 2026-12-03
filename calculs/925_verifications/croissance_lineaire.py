# Dossier 925 (V2) — linéarisation numérique (hessien sur le jet) de rho F + bloc khronométrique + gravité newtonienne en 1+1 ;
# racine instable de det M(s,k) comparée au taux de poussière sqrt(4 pi G rho), pour gamma = 0,1 et 1e-7.
import numpy as np
from scipy.optimize import brentq
def make_L(gam,Dl,al,lk,G,r0):
    w=1/np.sqrt(1+gam*Dl**2); T0=(1+Dl)*w; P=1/(8*np.pi*G)
    def L(J):
        d,ph,h,f=J.reshape(4,6)
        gp=lambda c,b:(lambda tt,xx:(b+c[1]+c[3]*tt+c[4]*xx, c[2]+c[4]*tt+c[5]*xx))
        vp=lambda c:(lambda tt,xx:c[0]+c[1]*tt+c[2]*xx+0.5*c[3]*tt*tt+c[4]*tt*xx+0.5*c[5]*xx*xx)
        gT=gp(h,T0); gth=gp(ph,w); Phi=vp(f); gPhi=gp(f,0.0)
        N=lambda tt,xx: np.sqrt(1+2*Phi(tt,xx))
        def nf(tt,xx):
            Tt,Tx=gT(tt,xx); NN=N(tt,xx); Q=np.sqrt(Tt**2/NN**2-Tx**2)
            return np.array([-Tt/Q,-Tx/Q]),np.array([Tt/(NN**2*Q),-Tx/Q]),NN,Q
        nlo,nup,NN,Q=nf(0,0); e=1e-5
        dn=lambda fun,i:(fun(e,0)-fun(-e,0))/(2*e) if i==0 else (fun(0,e)-fun(0,-e))/(2*e)
        K=(dn(lambda a,b:nf(a,b)[2]*nf(a,b)[1][0],0)+dn(lambda a,b:nf(a,b)[2]*nf(a,b)[1][1],1))/NN
        Nt=dn(N,0); Nx=dn(N,1); Gam=np.zeros((2,2,2)); Gam[0,0,0]=Nt/NN; Gam[0,0,1]=Gam[0,1,0]=Nx/NN; Gam[1,0,0]=NN*Nx
        dnlo=np.array([[dn(lambda a,b,m=m:nf(a,b)[0][m],nu) for nu in range(2)] for m in range(2)])
        a_lo=np.array([sum(nup[nu]*(dnlo[m,nu]-sum(Gam[l,m,nu]*nlo[l] for l in range(2))) for nu in range(2)) for m in range(2)])
        asq=-a_lo[0]**2/NN**2+a_lo[1]**2
        tht,thx=gth(0,0); X=tht**2/NN**2-thx**2; Om=nup[0]*tht+nup[1]*thx
        F=0.5*(X-1)+gam/2*(Om-Q)**2
        return NN*r0*(1+d[0])*F+NN*P/2*(al*asq-lk*K**2)-P*gPhi(0,0)[1]**2
    return L
def hessian(L,n=24,hh=2e-4):
    H=np.zeros((n,n)); z=np.zeros(n)
    for i in range(n):
        for j in range(i,n):
            ei=np.zeros(n);ej=np.zeros(n);ei[i]=hh;ej[j]=hh
            H[i,j]=H[j,i]=(L(z+ei+ej)-L(z+ei-ej)-L(z-ei+ej)+L(z-ei-ej))/(4*hh*hh)
    return H
def Bm(s,k):
    row=np.array([1,s,1j*k,s*s,s*1j*k,-k*k]); B=np.zeros((24,4),complex)
    for a in range(4): B[6*a:6*a+6,a]=row
    return B
r0=1.0; G=1e-3/(4*np.pi)
for gam in [0.1,1e-7]:
    for Dl in [1e-4,1e-2]:
        al=1e-7; H=hessian(make_L(gam,Dl,al,al/(1-2*al),G,r0))
        for k in [0.3,1.0,3.0]:
            fs=lambda s:np.real(np.linalg.det(Bm(-s,-k).T@H@Bm(s,k))); ss=np.linspace(1e-3,0.2,400); v=[fs(q) for q in ss]
            roots=[brentq(fs,ss[i],ss[i+1]) for i in range(len(ss)-1) if np.sign(v[i])!=np.sign(v[i+1])]
            print(f"gamma={gam:g} Delta={Dl:g} k={k}: racine instable {['%.7f'%r for r in roots]} ; poussière {np.sqrt(4*np.pi*G*r0):.7f}")
