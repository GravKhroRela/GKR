import sys; sys.path.insert(0,'/home/claude/dossiers/1279_cohesion_gap/V')
from v1279_sparc import *
from scipy.optimize import minimize
print('B2 : effet du bord (kap=1, M=1e5, b=.02) ; loi(R) contre GM/2kap')
M,b,kap=1e5,.02,1.
for R in (20,60,300,1500,10000.):
    x=b*.3*np.sinh(np.linspace(0,np.arcsinh(R/(.3*b)),4001)); x[-1]=R; gb=G*M*x/(x*x+b*b)**1.5/A0
    q,rc,E,res=solve(x,gb,1,kap); w=(1+(x/b)**2)**-2.5*x**3; I=lambda f:np.sum(.5*(f[1:]+f[:-1])*np.diff(x))
    print(R,'ratio/(borne/2)=%.5f'%(I(w*q)/I(w*gb)/(8/3*b*b/kap)),'q(R)/(GM/2kap)=%.3f'%(q[-1]*A0/(G*M/2/kap)))
print('B3 : minimisation directe a h fixe, d,z,Y libres ; attendu g=g_b+sqrt(a0 g_b) si g_b<a0, g_b+a0 au-dela')
C2=np.cos((np.arange(256)+.5)/256*2*np.pi)**2
def f(v,h,A=3.):
    d,z,Y=v; Y=abs(Y); a=d*d*C2+z*z*(1-C2)+1e-14
    return .5*(d*d+z*z)+3*Y*Y-A*np.mean(np.where(a>1e-6,2/(3*a)*((a+Y*Y)**1.5-Y**3),Y))-h*Y
for gb in (.01,.1,.5,.9,1.1,3.):
    h=6*gb/4; best=min((minimize(f,s,args=(h,),method='Nelder-Mead',options=dict(xatol=1e-9,fatol=1e-14,maxiter=8000)) for s in ([1,1,.1],[1,.3,.5],[.3,1,1.],[.1,.1,1.],[1,0.01,.3])),key=lambda o:o.fun)
    d,z,Y=best.x; print('g_b/a0',gb,'d,z,Y',np.round(best.x,5),'g=%.6f'%(2*abs(Y)+gb/2),'attendu %.6f'%(gb+min(np.sqrt(gb),1)),'loi %.6f'%(gb+L.law_q(gb)))
print('A1 : critere d unicite gamma*(s) : G(s)=4s^3(1-s)/(1+s^2)-2 gam s^4/(1-s^4) decroissante en s')
s=np.linspace(1e-3,1-1e-4,200001)
A_=4*s**3*(1-s)/(1+s*s); B_=2*s**4/(1-s**4); dA=4*((3*s**2-4*s**3)*(1+s*s)-2*s*(s**3-s**4))/(1+s*s)**2; dB=8*s**3/(1-s**4)**2
gs=dA/dB; law=2*(1-s)**2*(1+s)/s; lam=gs/law
i=lam.argmax(); print('lambda*=g_b/V1 requis : max',lam[i],'a s',s[i],'; s->0',lam[0],'; gamma* monotone (croit quand s decroit) dans la zone gamma*>0 :',np.all(np.diff(gs[gs>0])<=0),'zone s<',s[gs>0].max())
