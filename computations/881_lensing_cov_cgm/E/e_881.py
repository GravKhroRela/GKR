import numpy as np, sys
from scipy.optimize import nnls
src=open('computations/880_lensing_dispersion/e_880.py').read().split('res={}')[0]
src=src.replace('-1.5*0.45','-1.5*BETA')
BETA=0.45
exec(src)
# --- Bregman anchor : M_gas(250 kpc) for M200=2e12
def mgas(r,M2,fcg,beta):
    R2=(3*M2/(4*np.pi*200*127.0))**(1/3); rc=0.1*R2
    F=lambda X: np.trapezoid((1+np.linspace(0,X,2000)**2)**(-1.5*beta)*np.linspace(0,X,2000)**2,np.linspace(0,X,2000))
    return fcg*0.157*M2*F(min(r,R2)/rc)/F(R2/rc)
# --- Mistele covariance
TH=np.linspace(1e-4,np.pi/2,4000)
def Amat(Rn):
    n=len(Rn); A=np.zeros((n,n)); lR=np.log(Rn)
    for i in range(n):
        s=Rn[i]/np.sin(TH); ls=np.log(s); w=np.gradient(TH)
        for t in range(len(TH)):
            if ls[t]>=lR[-1]: A[i,-1]+=w[t]*Rn[-1]/s[t]; continue
            j=np.searchsorted(lR,ls[t])-1; j=max(j,0); f=(ls[t]-lR[j])/(lR[j+1]-lR[j])
            A[i,j]+=w[t]*(1-f); A[i,j+1]+=w[t]*f
    return A
def covV(pts):
    R=np.array([p[0] for p in pts]); V=np.array([p[1][0] for p in pts]); sV=np.array([p[1][1] for p in pts]); sy=np.array([p[1][2] for p in pts])
    A=Amat(R); sg=2*V*sV/R; d,_=nnls(A**2,sg**2); Cg=A@np.diag(d)@A.T
    rho=Cg/np.sqrt(np.outer(np.diag(Cg),np.diag(Cg)))
    return rho*np.outer(sV,sV)+np.diag(sy**2)
if __name__=='__main__':
    for f in (0.3,0.5):
        for b in (0.45,0.35): print(f"anchor f={f} beta={b}: Mgas(250)={mgas(250,2e12,f,b):.3e}")
    # overview of the correlations
    pts=[(R,v[1]) for R,v in rows['All'] if v[1] is not None]; C=covV(pts); s=np.sqrt(np.diag(C))
    np.set_printoptions(precision=2,suppress=True,linewidth=150); print((C/np.outer(s,s))[:8,:8])
