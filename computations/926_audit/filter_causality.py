# Studies 923/926 — group velocity of the condensate branches with the spring (gradient coefficient 1 + kappa f(k)^2),
# f(k) = 1/(1 + (k l_f)^2) ; units c = m = 1 ; homogeneous circular background.
import numpy as np
k=np.logspace(-3,3,400001); kap=10.0
for gam in [0.1,1e-7]:
    A=1+gam
    for lf in [0.0,1.0,2.0,3.0,5.0,10.0]:
        a=1+kap*(1/(1+(k*lf)**2) if lf>0 else 1.0)**2
        w=np.sqrt(1+A*a*k*k)/A; vg=np.gradient(w,k)
        print(f"gamma={gam:g} l_f={lf:4.1f} lambda_C : max group velocity = {vg.max():.4f} c ; front = {vg[-1]:.4f} c")
