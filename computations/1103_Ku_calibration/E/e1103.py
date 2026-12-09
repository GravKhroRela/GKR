# E 1103: K_u from measured dwarf charge profiles (Read+2019) and SPARC.
import sys, os, numpy as np, pandas as pd
sys.path.insert(0,'/home/claude/gkr/dossier_1102/E'); import e1102_lib as L
from scipy.optimize import brentq, minimize
from scipy.integrate import quad
G=L.G; rhoc=L.rhoc; ss=L.ss; D=L.D
rho_crit=277.5*0.674**2  # Msun/kpc^3 (h^2 * 277.5)
K1=np.pi*ss**2/(2*G)
def prof(g,rhos,rs):
    f=lambda r: rhos*(r/rs)**(-g)*(1+r/rs)**(g-3)
    def M(r): return quad(lambda x:4*np.pi*x**2*f(x),0,r,limit=200)[0]
    return f,M
def fit(rho150,M200,g):
    r200=(3*M200/(4*np.pi*200*rho_crit))**(1/3)
    def eq(lrs):
        rs=np.exp(lrs); rhos=rho150/((0.15/rs)**(-g)*(1+0.15/rs)**(g-3))
        return prof(g,rhos,rs)[1](r200)/M200-1
    lrs=brentq(eq,np.log(1e-3),np.log(1e3)); rs=np.exp(lrs); rhos=rho150/((0.15/rs)**(-g)*(1+0.15/rs)**(g-3))
    return rhos,rs,r200
def obj(rhos,rs,g,edge,rp=None,Vh=200.,N=140,rmin=1e-3):
    f,M=prof(g,rhos,rs)
    if edge=='jacobi':
        R=rs
        for _ in range(200):
            Rn=(G*M(R)*rp**2/(2*Vh**2))**(1/3)
            if abs(Rn-R)<1e-6*R: break
            R=Rn
    else:
        R=brentq(lambda r:f(r)-12.55*rhoc,0.01,1e4)
    r=np.geomspace(rmin,R,N); rho=np.array([f(x) for x in r]); Mr=np.array([M(x) for x in r]); q=G*Mr/r**2
    return L.Obj(r,rho,q),R
# relaxed-penalty nonlinear energy
def Fmin_relaxed(o,K):
    rho_s2=None
    A1=o.A-D   # U1+B-rho ss^2
    def F(ui):
        u=np.append(ui,0.); du=np.diff(u); lam=L.lam(u)
        e=A1*lam-o.B*lam**2+D*lam/(1+lam)
        de=(A1-2*o.B*lam+D/(1+lam)**2)*L.dlam(u)
        f=0.5*K*np.sum(o.wm*du**2)+np.sum(o.w*e)
        gr=np.zeros_like(u); gr[:-1]-=K*o.wm*du; gr[1:]+=K*o.wm*du; gr+=o.w*de
        return f,gr[:-1]
    best=None
    for x0 in (np.ones(len(o.r)-1)*0.999, np.ones(len(o.r)-1)*0.3):
        res=minimize(F,x0,jac=True,method='L-BFGS-B',bounds=[(0,1)]*(len(o.r)-1),options=dict(maxiter=4000))
        if best is None or res.fun<best.fun: best=res
    return best.fun,np.append(best.x,0.)
