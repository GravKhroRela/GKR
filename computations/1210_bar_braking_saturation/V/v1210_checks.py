"""V_1210: closed-form checks of the potential and ceilings (Q1)."""
import numpy as np
from scipy.integrate import quad
from v1210_model import Vp, V, Vpp, A0
out=[]
for x in [0.3,0.6,0.853,0.99]:
    p=x*A0
    num=quad(Vp,0,p)[0]
    out.append(f"x={x}: V closed={V(p):.6e} quad={num:.6e}  Vpp closed={Vpp(p):.6f} num={(Vp(p+1e-3)-Vp(p-1e-3))/2e-3:.6f}")
out.append(f"V(a0)/a0^2 = {V(A0*(1-1e-15))/A0**2:.6f} (expect 5/3)")
# ceilings as function of x=q0/a0 in units of a0^2/s
for x in [0.5,0.6,0.7,0.736,0.8,0.853,0.9]:
    q=x*A0
    ep=(V(A0)-V(q))/A0**2; epa=(V(A0)-V(q)-Vp(q)*(A0-q))/A0**2
    out.append(f"x={x}: eps_perp*s/a0^2={ep:.4f}  eps_par*s/a0^2={epa:.4f}  ratio par/perp={epa/ep:.3f}")
open("v1210_checks_output.txt","w").write("\n".join(out)+"\n"); print("\n".join(out))
