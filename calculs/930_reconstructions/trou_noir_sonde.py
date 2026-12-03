# Reconstruction (dossier 930) — horloge stationnaire sur Schwarzschild avec le bloc khronométrique seul.
# T = t + h(r), s = u^r, N = sqrt(f + s^2), f = 1 - r_s/r ; lagrangien radial L = r^2 [N'^2 - (s' + 2s/r)^2] (unités r_s = 1).
# Point sonique à l'horizon : régularité s'(1) = (8 s_h^4 - 1)/(4 s_h) ; tir sur s_h pour que s -> 0 à l'infini ;
# horizon universel là où N = 0 (f + s^2 = 0). Article : N(r_s) = 0,3439, r_UH = 0,7095 r_s.
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
f=lambda r: 1-1/r; fp=lambda r: 1/r**2; fpp=lambda r: -2/r**3
def L(r,s,sp):
    N2=f(r)+s*s; Np=(fp(r)+2*s*sp)/(2*np.sqrt(N2)); return r*r*(Np**2-(sp+2*s/r)**2)
def d(fun,x,h): return (fun(x+h)-fun(x-h))/(2*h)
def rhs(r,y):
    s,sp=y; h=1e-6
    P=lambda rr,ss,pp: d(lambda q: L(rr,ss,q),pp,h)
    Q=d(lambda q: L(r,q,sp),s,h)
    Pr=d(lambda q: P(q,s,sp),r,1e-5); Ps=d(lambda q: P(r,q,sp),s,1e-5); Psp=d(lambda q: P(r,s,q),sp,1e-5)
    return [sp,(Q-Pr-Ps*sp)/Psp]
def depart(sh,sens,eps=1e-3):
    sph=(8*sh**4-1)/(4*sh); r0=1+sens*eps; return r0,[sh+sph*(r0-1),sph]
def queue(sh,rmax=40.0):
    r0,y0=depart(sh,+1)
    sol=solve_ivp(rhs,(r0,rmax),y0,rtol=1e-9,atol=1e-12,method='LSODA')
    return sol.y[0,-1]*sol.t[-1]**2 if sol.success else np.nan
grid=np.linspace(0.2,0.9,36); val=[queue(x) for x in grid]
i=[k for k in range(len(grid)-1) if np.isfinite(val[k]) and np.isfinite(val[k+1]) and np.sign(val[k])!=np.sign(val[k+1])]
sh=brentq(queue,grid[i[0]],grid[i[0]+1],xtol=1e-12)
print(f"s_h = {sh:.8f} ; N(r_s) = |s_h| = {abs(sh):.6f}")
r0,y0=depart(sh,-1)
ev=lambda r,y: f(r)+y[0]**2; ev.terminal=True
sol=solve_ivp(rhs,(r0,0.3),y0,rtol=1e-10,atol=1e-12,method='LSODA',events=ev)
print("horizon universel r_UH/r_s =", sol.t_events[0][0] if len(sol.t_events[0]) else "non atteint")
