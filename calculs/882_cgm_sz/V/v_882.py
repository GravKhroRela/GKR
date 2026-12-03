import numpy as np
from scipy.optimize import brentq, nnls
from scipy.integrate import quad
# --- constantes
Gk=4.30091e-6; a0=1.132e-10*3.0857e19/1e6; Bc=6*a0
h=0.674; Om=0.315; Ob=0.0493; ns=0.965; s8=0.811; rhoc=277.5*h*h  # Msun/kpc^3
fdm=1-Ob/Om
# --- loi
yy=np.geomspace(1e-10,1e3,200001); Dd=yy*(np.sqrt(1+9*yy*yy)-3*yy)
gNt=2*Bc*(yy-Dd); gt=Bc*(2*yy-Dd)
def gl(gN): return np.interp(gN,gNt,gt) if gN<gNt[-1] else gN+a0
# --- SHMR Kravtsov18 (forme Behroozi), appliquée à M_bar
def fx(x,al=-1.750,de=4.290,ga=0.595): return -np.log10(10**(al*x)+1)+de*np.log10(1+np.exp(x))**ga/(1+np.exp(10**(-x)))
def Mh_of(Mb): return 10**brentq(lambda lm: 11.43-1.663+fx(lm-11.43)-fx(0)-np.log10(Mb),9.5,16.5)
# --- données (positions d'octets du MRT)
D={}
for l in open('donnees/donnees_web/mistele24_table1_mrt.txt'):
    if not l[:3] in ('All','LTG','ETG'): continue
    s=l[:24].strip(); R=float(l[25:32]); b=[]
    for j in range(4):
        o=33+21*j
        try: b.append((float(l[o:o+6]),float(l[o+7:o+13]),float(l[o+14:o+20])))
        except ValueError: b.append(None)
    D.setdefault(s,[]).append((R,b))
lMb=[10.2,10.65,10.95,11.25]; be=[0.3,0.57,0.95,1.25]
# --- spectre EH98 sans oscillations, normalisé sigma8
th=2.7255/2.7; wm=Om*h*h; wb=Ob*h*h; fb=Ob/Om
sMpc=44.5*np.log(9.83/wm)/np.sqrt(1+10*wb**0.75)
aG=1-0.328*np.log(431*wm)*fb+0.38*np.log(22.3*wm)*fb*fb
def Tk(k):  # k en h/Mpc
    Ge=Om*h*(aG+(1-aG)/(1+(0.43*k*h*sMpc)**4)); q=k*th*th/Ge
    L=np.log(2*np.e+1.8*q); C=14.2+731/(1+62.5*q); return L/(L+C*q*q)
kg=np.geomspace(1e-5,2e3,400001); P0=kg**ns*Tk(kg)**2
W=lambda x: 3*(np.sin(x)-x*np.cos(x))/x**3
s2=np.trapezoid(P0*W(8*kg)**2*kg**3/(2*np.pi**2),np.log(kg)); P0*=s8**2/s2
Ez=lambda a: np.sqrt(Om/a**3+1-Om)
Dg=lambda a: Ez(a)*quad(lambda x: 1/(x*Ez(x))**3,1e-8,a)[0]
z=0.2; D2=(Dg(1/(1+z))/Dg(1.0))**2
rhom_SI=Om*rhoc*1.989e30/(3.0857e19)**3; Mpch=3.0857e22/h
def genv(Rk,b):  # (km/s)^2 = g*R
    x=kg*(1+z)*Rk/1e3*h
    I=np.trapezoid(D2*P0*(np.sin(x)/x-np.cos(x))*kg,np.log(kg))*Mpch**2
    g=2/np.pi*6.674e-11*b*rhom_SI*(1+z)/(Rk*3.0857e19)*I
    return g*Rk*3.0857e19/1e6
# --- modèles
import sys
FL=[float(a) for a in sys.argv[1:5]]; BETA=0.45; FCGM=0.0
def build(Mb,dlog):
    M2=Mh_of(Mb)*10**dlog; R2=(3*M2/(4*np.pi*200*rhoc))**(1/3)
    c=10**(0.905-0.101*np.log10(M2*h/1e12)); rs=R2/c; mu=lambda x: np.log1p(x)-x/(1+x)
    MN=lambda r: M2*mu(r/rs)/mu(c); rc=0.1*R2
    xx=np.linspace(0,R2/rc,4001); cum=np.concatenate([[0],np.cumsum(0.5*np.diff(xx)*((1+xx[1:]**2)**(-1.5*BETA)*xx[1:]**2+(1+xx[:-1]**2)**(-1.5*BETA)*xx[:-1]**2))])
    Mb_r=lambda r: Mb+FCGM*Ob/Om*M2*np.interp(min(r,R2)/rc,xx,cum)/cum[-1]
    def Mreal(r):
        ri=brentq(lambda q: q*MN(q)-r*(Mb_r(r)+fdm*MN(q)),1e-4*r,1e3*r); return Mb_r(r)+fdm*MN(ri)
    Mlaw=lambda r: gl(Gk*Mb_r(r)/r**2)*r*r/Gk
    rg=np.geomspace(5,3*R2,600); d=np.array([Mlaw(r)-Mreal(r) for r in rg])
    i=np.where((d[:-1]<=0)&(d[1:]>0))[0]; RG=rg[i[-1]] if i.size else (3*R2 if d[-1]<=0 else 0.0)
    return {'loi':Mlaw,'LCDM':Mreal,'G':lambda r: Mlaw(r) if r<RG else Mreal(r)}
# --- covariance (anneaux constants par morceaux, intégrale angulaire analytique)
def cov(R,V,sV,sy):
    n=len(R); e=np.concatenate([[R[0]/np.sqrt(R[1]/R[0])],np.sqrt(R[:-1]*R[1:]),[R[-1]*np.sqrt(R[-1]/R[-2])]])
    A=np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            lo,hi=e[j],e[j+1]
            if hi<=R[i]: continue
            A[i,j]=np.arcsin(min(1,R[i]/lo))-np.arcsin(R[i]/hi)
        u=R[i]/e[-1]; A[i,-1]+=e[-1]/R[i]*(1-np.sqrt(1-u*u))
    sg=2*V*sV/R; d,_=nnls(A**2,sg**2); C=A@np.diag(d)@A.T; s=np.sqrt(np.diag(C))
    return C/np.outer(s,s)*np.outer(sV,sV)+np.diag(sy**2)
# --- calcul
x5,w5=np.polynomial.hermite_e.hermegauss(5); w5/=w5.sum(); SIG=0.2
Rall=sorted({R for s in D for R,_ in D[s] if R<=300})
MOD={}
for k in range(4):
    FCGM=FL[k]
    acc={m:np.zeros(len(Rall)) for m in ('loi','G','LCDM')}
    for xg,wg in zip(x5,w5):
        mm=build(10**lMb[k],SIG*xg)
        for m in acc: acc[m]+=wg*np.array([Gk*mm[m](r)/r for r in Rall])
    ge=np.array([genv(r,be[k]) for r in Rall])
    MOD[k]={m:dict(zip(Rall,np.sqrt(acc[m]+ge))) for m in acc}
for s in ('All','LTG','ETG'):
    cd={m:0.0 for m in ('loi','G','LCDM')}; cf=dict(cd)
    for k in range(4):
        p=[(R,b[k]) for R,b in D[s] if b[k] is not None]
        if len(p)<2: continue
        R=np.array([q[0] for q in p]); V=np.array([q[1][0] for q in p]); sV=np.array([q[1][1] for q in p]); sy=np.array([q[1][2] for q in p])
        C=cov(R,V,sV,sy); m3=R<=300; Ci=np.linalg.inv(C[np.ix_(m3,m3)])
        for m in cd:
            r=V[m3]-np.array([MOD[k][m][x] for x in R[m3]]); cd[m]+=np.sum(r*r/np.diag(C)[m3]); cf[m]+=r@Ci@r
    print(f"V {s}: cov G-loi {cf['G']-cf['loi']:+.1f} | diag G-loi {cd['G']-cd['loi']:+.1f} | cov LCDM-loi {cf['LCDM']-cf['loi']:+.1f} | chi2 loi cov {cf['loi']:.1f}")
