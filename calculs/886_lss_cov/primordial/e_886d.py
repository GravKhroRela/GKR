import numpy as np
from scipy.integrate import solve_ivp
# variables logarithmiques : x=ln t ; phi=k*H^(1/4) ; on intègre en k pour la stabilité
# phi=k(t) (2t)^(-1/4)
for k0 in (0.6,0.75,0.9,1.0):
    def f(t,y):
        return [y[1],-1.5/t*y[1]-10*y[0]**9]
    out=[]; t0=1.0; y=[k0*0.5**0.25,0.0]
    for t1 in (1e2,1e4,1e6,1e8,1e10,1e12,1e14):
        s=solve_ivp(f,(t0,t1),y,rtol=1e-10,atol=1e-30,method='DOP853'); y=s.y[:,-1]; t0=t1
        E=0.5*y[1]**2+y[0]**10; out.append(E**0.1/(1/(2*t1))**0.25)
    print(f"k0={k0}: "+' '.join(f"{o:.2f}" for o in out))
