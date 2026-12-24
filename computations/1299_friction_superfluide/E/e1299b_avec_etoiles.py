"""1299b — Mach = r/√κ dans la partie isotherme ; friction stellaire ajoutée (Chandrasekhar), Fornax et Éridan II."""
import sympy as sp, numpy as np, pandas as pd
from scipy.special import erf
from scipy.integrate import solve_ivp
hb,m,G_,k,V,r=sp.symbols('hbar m G kappa V r',positive=True)
cs_=hb/m*sp.sqrt(4*sp.pi*(G_*k*m**3/hb**2)*(V**2/(4*sp.pi*G_*r**2))/m); print("c_s =",sp.simplify(cs_),"; Mach =",sp.simplify(V/cs_))
G=4.30091e-6; Gyr=0.9778; hbar=1.0546e-34; mb=3*1.78266e-36; aa=9e-11; Msun=1.989e30; kpc=3.0857e19
csf=lambda rho: hbar/mb*np.sqrt(4*np.pi*aa*rho*Msun/kpc**3/mb)/1e3
def ch(M,rho,V,sig,lnL):
    X=V/(np.sqrt(2)*sig); return 4*np.pi*G**2*M**2*rho*lnL/V**2*(erf(X)-2*X/np.sqrt(np.pi)*np.exp(-X**2))
def run(name,M,r0,rho,rhos,Vc,dL,sig,T=12.0):
    out={}
    def F(r,mode):
        V=Vc(r); lnL=max(np.log(r/max(0.005,G*M/V**2)),0.5); Fs=ch(M,rhos(r),V,sig,lnL)
        if mode=="CDM": return Fs+ch(M,rho(r),V,sig,lnL)
        Mc=V/csf(rho(r)); return Fs+(0 if Mc<1 else 4*np.pi*G**2*M**2*rho(r)/V**2*(lnL+0.5*np.log(1-1/Mc**2)))
    for mode in ("CDM","GKR"):
        rhs=lambda t,y:[-F(max(y[0],1e-4),mode)*max(y[0],1e-4)/(M*dL(max(y[0],1e-4)))]
        ev=lambda t,y:y[0]-0.003; ev.terminal=True
        s=solve_ivp(rhs,[0,T/Gyr],[r0],events=ev,rtol=1e-6,max_step=0.5)
        out[mode]=("%.1f Gyr"%(s.t_events[0][0]*Gyr) if len(s.t_events[0]) else "> 12 Gyr", round(s.y[0][-1]*1e3))
    return dict(objet=name,r0_pc=round(r0*1e3),Mach=round(Vc(r0)/csf(rho(r0)),2),etoiles_sur_charge=round(rhos(r0)/rho(r0),2),
                CDM=out["CDM"][0],r12_CDM=out["CDM"][1],GKR=out["GKR"][0],r12_GKR=out["GKR"][1])
rows=[]; sig=11.7; K=sig**2/(2*np.pi*G); rc=np.sqrt(K/1e8-0.15**2); r0c=K/rc**2; b=0.546; Ms=4.3e7
rhoF=lambda r: r0c/(1+(r/rc)**2); rhosF=lambda r: 3*Ms/(4*np.pi*b**3)*(1+r**2/b**2)**-2.5
VcF=lambda r: np.sqrt(G*(4*np.pi*r0c*rc**2*(r-rc*np.arctan(r/rc))+Ms*r**3/(r**2+b**2)**1.5)/r)
dF=lambda r: ((r+1e-4)*VcF(r+1e-4)-(r-1e-4)*VcF(r-1e-4))/2e-4
for nom,M,R in [("Fornax GC1",0.37e5,1.60),("Fornax GC2",1.82e5,1.05),("Fornax GC3",3.63e5,0.43),("Fornax GC4",1.32e5,0.24),("Fornax GC5",1.86e5,1.43)]:
    rows.append(run(nom,M,R,rhoF,rhosF,VcF,dF,sig))
sig=6.9; A=3*sig**2*0.37/G/0.37**2; Mse=8.3e4; be=0.28/1.3
rhoE=lambda r: A/(2*np.pi*r); rhosE=lambda r: 3*Mse/(4*np.pi*be**3)*(1+r**2/be**2)**-2.5; VcE=lambda r: np.sqrt(G*A*r)
for r0 in (0.023,0.045,0.1): rows.append(run("Eridan II (pic)",4.3e3,r0,rhoE,rhosE,VcE,lambda r:1.5*VcE(r),sig))
print(pd.DataFrame(rows).to_string(index=False))
