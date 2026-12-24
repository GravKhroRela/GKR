"""1299 — Absence de frottement sous la vitesse du son du condensat (Fornax, Éridan II).
c_s = (ħ/m) sqrt(4π a ρ/m), a = Gκm³/ħ² ≈ 9e-11 m (3 eV, κ = 0,1 kpc²). Condensat : friction nulle si Mach < 1 (Astrakharchik–Pitaevskii 2004),
gazeuse supersonique sinon (Ostriker 1999). Thermique : densité uniforme ρ_sat = V_f²/(4πG r_f²), r_f = 320 (V/300)^-0.5 kpc ; gaz subsonique (Ostriker).
Référence : Chandrasekhar sans collisions dans le même profil.
"""
import numpy as np, pandas as pd
from scipy.special import erf
from scipy.integrate import solve_ivp
G=4.30091e-6; Gyr=0.9778; hbar=1.0546e-34; m=3*1.78266e-36; a=9e-11; Msun=1.989e30; kpc=3.0857e19
cs=lambda rho: hbar/m*np.sqrt(4*np.pi*a*rho*Msun/kpc**3/m)/1e3
rho_sat=lambda V: V**2/(4*np.pi*G*(320*(V/300)**-0.5)**2)
def run(name,M,r0,rho,Vc,dL,sig,Vf,T=12.0):
    rs=rho_sat(Vf); out={}
    def F(r,mode):
        V=Vc(r); lnL=max(np.log(r/max(0.005,G*M/V**2)),0.5)
        if mode=="CDM":
            X=V/(np.sqrt(2)*sig); return 4*np.pi*G**2*M**2*rho(r)*lnL/V**2*(erf(X)-2*X/np.sqrt(np.pi)*np.exp(-X**2))
        rt=min(rs,rho(r)); rc=rho(r)-rt; Mc=V/cs(rc); Ic=0 if Mc<1 else lnL+0.5*np.log(1-1/Mc**2)
        Mt=min(V/sig,0.999); It=0.5*np.log((1+Mt)/(1-Mt))-Mt
        return 4*np.pi*G**2*M**2*(rc*Ic+rt*It)/V**2
    for mode in ("CDM","GKR"):
        rhs=lambda t,y:[-F(max(y[0],1e-4),mode)*max(y[0],1e-4)/(M*dL(max(y[0],1e-4)))]
        ev=lambda t,y:y[0]-0.003; ev.terminal=True
        s=solve_ivp(rhs,[0,T/Gyr],[r0],events=ev,rtol=1e-6,max_step=0.5)
        out[mode]=("%.1f Gyr"%(s.t_events[0][0]*Gyr) if len(s.t_events[0]) else "> 12 Gyr", round(s.y[0][-1]*1e3))
    V=Vc(r0); return dict(objet=name,r0_pc=round(r0*1e3),Vc=round(V,1),cs=round(cs(rho(r0)),1),Mach=round(V/cs(rho(r0)),2),
                          chute_CDM=out["CDM"][0],r12_CDM=out["CDM"][1],chute_GKR=out["GKR"][0],r12_GKR=out["GKR"][1])
rows=[]
sig=11.7; K=sig**2/(2*np.pi*G); rc=np.sqrt(K/1e8-0.15**2); r0c=K/rc**2
rhoF=lambda r: r0c/(1+(r/rc)**2); VcF=lambda r: np.sqrt(G*(4*np.pi*r0c*rc**2*(r-rc*np.arctan(r/rc))+4.3e7*r**3/(r**2+0.546**2)**1.5)/r)
dF=lambda r: ((r+1e-4)*VcF(r+1e-4)-(r-1e-4)*VcF(r-1e-4))/2e-4
for nom,M,R in [("Fornax GC1",0.37e5,1.60),("Fornax GC2",1.82e5,1.05),("Fornax GC3",3.63e5,0.43),("Fornax GC4",1.32e5,0.24),("Fornax GC5",1.86e5,1.43)]:
    rows.append(run(nom,M,R,rhoF,VcF,dF,sig,18.0))
sig=6.9; A=3*sig**2*0.37/G/0.37**2; rhoE=lambda r: A/(2*np.pi*r); VcE=lambda r: np.sqrt(G*A*r)
for r0 in (0.023,0.045,0.1): rows.append(run("Eridan II (pic)",4.3e3,r0,rhoE,VcE,lambda r:1.5*VcE(r),sig,10.0))
print(pd.DataFrame(rows).to_string(index=False)); print("c_s(0,01 Msun/pc³) =",round(cs(1e7),1),"km/s")
