import sys; sys.path.insert(0,'/home/claude/dossiers/1279_cohesion_gap/V')
from v1279_sparc import *
from scipy.optimize import minimize_scalar, minimize
print('== B2 : separation S entre deux etoiles d un Plummer (b=1)')
t=(np.arange(4000)+.5)/4000*np.pi/2; r=np.tan(t); wt=3*r**2*(1+r*r)**-2.5*(1+r*r)*(np.pi/2/4000)
R1,R2=np.meshgrid(r,r); hi=np.maximum(R1,R2); lo=np.minimum(R1,R2)
S1=wt@(hi+lo**2/(3*hi))@wt; Sm=wt@(1/hi)@wt
print('norme',wt.sum(),'<S>/b',S1,'<1/S>b',Sm,'attendu 3pi/16=',3*np.pi/16,'<S>/<1/S>/b^2',S1/Sm)
print('  M       b     kap   R/b |  sig2/sigN2-1   borne=<S>/(k<1/S>)  rapport a borne  rapport a borne/2')
for kap in (.1,1.):
  for M,b in ((1e5,.02),(1e6,.05),(1e7,.05),(1e7,.3),(1e8,.1),(1e8,.02),(1e9,.02),(1e9,.1),(1e9,.5),(1e10,.1),(1e10,1.),(1e11,.05),(1e11,.3),(1e11,3.)):
    out=[]
    for N in (1500,3000):
      R=max(300*b,60*np.sqrt(kap),4*np.sqrt(G*M/A0)); x=b*.3*np.sinh(np.linspace(0,np.arcsinh(R/(.3*b)),N+1)); x[-1]=R
      gb=G*M*x/(x*x+b*b)**1.5/A0; q,rc,E,res=solve(x,gb,1,kap)
      rho=(1+(x/b)**2)**-2.5*x**3; I=lambda f:np.sum(.5*(f[1:]+f[:-1])*np.diff(x))
      out.append(I(rho*q)/I(rho*gb))
    B=S1/Sm*b*b/kap
    print(f'{M:.0e} {b:6.2f} {kap:5.1f} {R/b:8.0f} | {out[1]:.5e} (N/2: {out[0]:.5e})  {B:.4e}  {out[1]/B:.4f}  {2*out[1]/B:.4f}  rc={rc}')
print('== B3 : f avec K=1, K_Y=6, A=3 (fond d=z=1) ; g=w+g_b/2, w=2a0 Y/d0, g_b=4a0 h/(6K d0)')
# moyenne sur S^3 : t=X0^2+X3^2 uniforme sur [0,1], phi uniforme
xg,wg=np.polynomial.legendre.leggauss(60)
u=(xg+1)/2; T=u**2; WT=wg*u   # t=u^2 : dt=2u du, wg/2*2u
ph=(np.arange(64)+.5)/64*2*np.pi; C2=np.cos(ph)**2
def mean(d,z,Y): 
    # quadrature adaptee: u echelle Y -> integrale exacte en t a phi fixe
    a=d*d*C2+z*z*(1-C2); return np.mean(2/(3*a)*((a+Y*Y)**1.5-abs(Y)**3))
def fmin(Y,mode):
    f=lambda d,z:.5*(d*d+z*z)+3*Y*Y-3*mean(d,z,Y)
    if mode==0: return 1.,1.
    # points fixes : gradient nul (Newton numerique analytique)
    d=z=1.
    for k in range(400):
        def grads(d,z):
            a=d*d*C2+z*z*(1-C2)
            Fa=-(2/(3*a*a))*((a+Y*Y)**1.5-abs(Y)**3)+(1/a)*np.sqrt(a+Y*Y)
            return d-3*np.mean(Fa*2*d*C2), z-3*np.mean(Fa*2*z*(1-C2))
        gd,gz=grads(d,z)
        if mode==1: dn,zn=d-gd*.9,1.
        elif mode==2: dn,zn=d-gd*.9,z-gz*.9
        else: s=(gd+gz)/2; dn=zn=d-s*.9
        if abs(dn-d)+abs(zn-z)<1e-15: break
        d,z=dn,zn
    return d,z
def h_of(Y,d,z):
    a=d*d*C2+z*z*(1-C2); return 6*Y-3*np.mean(2/(3*a)*(3*Y*np.sqrt(a+Y*Y)-3*Y*Y))
for mode,nm in ((0,'fond fixe'),(1,'une amplitude (d libre, z fixe)'),(3,'une amplitude commune d=z'),(2,'deux amplitudes d, z')):
    L_=[]
    for Y in (.04,.02,.01,.005):
        d,z=fmin(Y,mode); h=h_of(Y,d,z); gb=4*h/6; g=2*Y+gb/2; L_.append((g-np.sqrt(gb))/gb)
    rich=[2*L_[i+1]-L_[i] for i in range(3)]; rr=[(4*rich[i+1]-rich[i])/3 for i in range(2)]
    print(nm,'C(Y)=',np.round(L_,6),'Richardson',np.round(rich,7),np.round(rr,8),'d,z a Y=.04:',fmin(.04,mode))
# identite exacte fond fixe = loi
for Y in (.1,1.,5.):
    h=h_of(Y,1.,1.); gb=4*h/6; q=L.law_q(gb); print('Y',Y,'g microscopique',2*Y+gb/2,'loi g_b+q',gb+q)
# bistabilite / hessien anisotrope au fond : fpp
e=1e-3; F=lambda a:.5*((1+a)**2+(1-a)**2)-3*mean(1+a,1-a,0.); print('raideur anisotrope d2f/de2 =',(F(e)+F(-e)-2*F(0))/e**2,'(attendu 1)')
