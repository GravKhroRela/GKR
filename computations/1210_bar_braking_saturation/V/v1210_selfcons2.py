"""V_1210: self-consistent braking with the detuning-limited perp ceiling (Q4) instead of the wall."""
import numpy as np
from v1210_model import *
out=[]
for name in ["A_McMillan17","C_light"]:
    ch=Charge(MODELS[name]); Rp=resonance(ch,"perp"); Rq=resonance(ch,"par")
    F2p=F2mean(Rp["r"],"perp"); F2q=F2mean(Rq["r"],"par")
    for cfac in [1.0,0.45,0.3,0.2]:   # perp effective ceiling / wall (Q4: 0.2-0.5 for downward sweeps)
        for I in [5e10,1e11,2e11,2.4e11,6e11]:
            Lp=cfac*Rp["eps"]*Rp["dMdOm"]/(I*OMB); Lq=Rq["eps"]*Rq["dMdOm"]/(I*OMB)
            Wp=np.pi*F2p/(4*M_AZ)*Rp["dMdOm"]/(I*OMB)*GYR; Wq=np.pi*F2q/(4*M_AZ)*Rq["dMdOm"]/(I*OMB)*GYR
            X=solve_selfconsistent([(Wp,Lp,fperp),(Wq,Lq,fpar)])
            Y=solve_selfconsistent([(94,Lp,fperp),(3.7,Lq,fpar)]); Z=solve_selfconsistent([(101,Lp,fperp),(4.8,Lq,fpar)])
            out.append(f"{name} ceil_perp={cfac:4.2f}*wall I={I:.1e}: Lp={Lp:.3f} Lq={Lq:.2f} | own: lin {Wp:.3g}+{Wq:.3g} -> |Ωdot|={X:.3g} | 1179 lin: -> {Y:.3g}..{Z:.3g}  [obs 4.5±1.4]")
open("v1210_selfcons2_output.txt","w").write("\n".join(out)+"\n"); print("\n".join(out))
