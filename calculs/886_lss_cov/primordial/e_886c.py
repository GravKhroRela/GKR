import numpy as np
from scipy.integrate import solve_ivp
# ère radiative, H=1/(2t), M=1, V=phi^10 (n=6 : |Psi|^{2n-2}=|Psi|^10), champ radial
for k0 in (0.5,1.0,2.0):
    t0=1.0; H0=0.5; phi0=k0*H0**0.25
    f=lambda t,y: [y[1],-1.5/t*y[1]-10*y[0]**9]
    ts=np.geomspace(t0,1e8,4000)
    s=solve_ivp(f,(t0,1e8),[phi0,0.0],t_eval=ts,rtol=1e-9,atol=1e-14,method='DOP853')
    phi,dphi=s.y; E=0.5*dphi**2+phi**10; amp=E**0.1   # amplitude d'énergie
    tr=(1/(2*s.t))**0.25
    for tt in (1e2,1e4,1e6,1e8):
        i=np.argmin(abs(s.t-tt)); print(f"k0={k0}: t={tt:.0e}  amp/(H M^3)^(1/4) = {amp[i]/tr[i]:.3f}")
