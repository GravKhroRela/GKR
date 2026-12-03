# Dossier 925 (V3, V4) — (i) variation exacte de J = sum rho_W G(sigma^2) contre le lagrangien local à poids gelés
# (noyau non symétrique, filtre) ; (ii) plus petite valeur propre du hessien cinétique en d_T Psi.
import numpy as np
rng=np.random.default_rng(3)
N=40; L=40.0; dx=L/N; x=np.arange(N)*dx; k=2*np.pi*np.fft.fftfreq(N,dx); I=np.eye(N)
D=np.real(np.fft.ifft(1j*k[:,None]*np.fft.fft(I,axis=0),axis=0))
F=np.real(np.fft.ifft((1/(1+(k*0.5)**2))[:,None]*np.fft.fft(I,axis=0),axis=0))
d=(x[:,None]-x[None,:]+L/2)%L-L/2
Wm=np.exp(-np.abs(d)/4.0)*(1+0.4*np.tanh(d/3.0)); Wm/=Wm.sum(1,keepdims=True)
kap=10.0; sstar=0.3**2; s_r,w_r,a_r=100.0,0.15,0.775; P={'lam':0.6}
def Phi(x_):
    t=np.clip((x_-a_r)/w_r,0,1); return np.where(x_<=a_r,0,np.where(x_<a_r+w_r,s_r*w_r*(t**3-t**4/2),s_r*(x_-a_r-w_r/2)))
def dPhi(x_):
    t=np.clip((x_-a_r)/w_r,0,1); return np.where(x_<=a_r,0,np.where(x_<a_r+w_r,s_r*(3*t**2-2*t**3),s_r))
G =lambda s:1.5*kap*(1-P['lam']**2)*s+P['lam']*sstar*Phi(s/sstar)
Gp=lambda s:1.5*kap*(1-P['lam']**2)+P['lam']*dPhi(s/sstar)
def parts(Ps,Pt):
    Pf=F@Ps; Ptf=F@Pt; DPf=D@Pf
    rho=Wm@np.abs(Ps)**2; S=Wm@np.abs(DPf)**2; pi=Wm@np.real(np.conj(Ptf)*DPf); E=Wm@np.abs(Ptf)**2
    return rho,S,pi,E,(S-pi**2/E)/(3*rho)
def J(Ps,Pt):
    rho,S,pi,E,s2=parts(Ps,Pt); return np.sum(rho*G(s2))
def Lloc(P0,Pt0):
    rho,S,pi,E,s2=parts(P0,Pt0); u=pi/E
    A0=Wm.T@(G(s2)-s2*Gp(s2)); Ks=Wm.T@Gp(s2); U=Wm.T@(Gp(s2)*u); Vt=Wm.T@(Gp(s2)*u*u)
    def f(Ps,Pt):
        Pf=F@Ps; Ptf=F@Pt; DPf=D@Pf
        return np.sum(A0*np.abs(Ps)**2+(Ks*np.abs(DPf)**2-2*U*np.real(np.conj(Ptf)*DPf)+Vt*np.abs(Ptf)**2)/3)
    return f
def fdgrad(f,Ps,Pt,h=1e-6):
    g=[]
    for arr in (0,1):
        for comp in (1,1j):
            for j in range(N):
                e=np.zeros(N,complex); e[j]=comp*h
                g.append((f(Ps+e,Pt)-f(Ps-e,Pt))/(2*h) if arr==0 else (f(Ps,Pt+e)-f(Ps,Pt-e))/(2*h))
    return np.array(g)
def field(v0,sv,fm=0.4,nfl=12):
    Ps=np.zeros(N,complex);Pt=np.zeros(N,complex)
    for i in range(nfl):
        p=2*np.pi*np.round((v0+sv*rng.standard_normal())*L/(2*np.pi))/L; w=np.sqrt(1+p*p); a=np.exp(2j*np.pi*rng.random())*(0.5+rng.random())
        if rng.random()>fm: ph=np.exp(1j*p*x); Ps+=a*ph; Pt+=-1j*w*a*ph
        else: ph=np.exp(-1j*p*x); Ps+=a*ph; Pt+=1j*w*a*ph
    return Ps,Pt
def hess_kin(Ps,Pt,gam=1e-7,h=1e-4):
    def gradPt(Q):
        out=[]
        for comp in (1,1j):
            for j in range(N):
                e=np.zeros(N,complex); e[j]=comp*1e-6; out.append((J(Ps,Q+e)-J(Ps,Q-e))/2e-6)
        return np.array(out)
    Hm=np.zeros((2*N,2*N))
    for c,comp in enumerate((1,1j)):
        for j in range(N):
            e=np.zeros(N,complex); e[j]=comp*h; Hm[:,c*N+j]=(gradPt(Pt+e)-gradPt(Pt-e))/(2*h)
    return np.linalg.eigvalsh((1+gam)*np.eye(2*N)-0.5*(Hm+Hm.T)).min()
Ps,Pt=field(0.1,0.3)
gJ=fdgrad(J,Ps,Pt); gL=fdgrad(Lloc(Ps,Pt),Ps,Pt)
print("adjoint : écart relatif max =",np.max(np.abs(gJ-gL))/np.max(np.abs(gJ)))
P2,Pt2=field(0.0,0.15); p=0.9/np.sqrt(1-0.81); w=np.sqrt(1+p*p); loc=np.exp(-((x-20)/0.6)**2)
P2=P2+2*loc*np.exp(1j*p*x); Pt2=Pt2+2*loc*(-1j*w)*np.exp(1j*p*x)
print("flot local à 0,9 c : plus petite valeur propre =",hess_kin(P2,Pt2))
P['lam']=0.0
for ub in [0.2,0.3,0.4]:
    pb=2*np.pi*np.round(ub/np.sqrt(1-ub**2)*L/(2*np.pi))/L; wb=np.sqrt(1+pb**2)
    P3=np.exp(1j*pb*x)*(1+0.3*np.cos(2*np.pi*x/L)); Pt3=-1j*wb*P3+0.05*np.exp(1j*pb*x)*np.sin(4*np.pi*x/L)
    rho,S,pi,E,s2=parts(P3,Pt3); borne=1+1e-7-(2/3)*1.5*kap*np.max(Wm.T@((pi/E)**2))
    print(f"phase figée, flot moyen u={pb/wb:.3f} : valeur propre min = {hess_kin(P3,Pt3):+.4f} ; borne = {borne:+.4f}")
