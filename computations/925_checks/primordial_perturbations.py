# Studies 925 (V1b) and 926 (M01) — relative amplification of linear perturbations around the Affleck--Dine background,
# with and without the gradient term of the spring (coefficient 1 + kappa f(k)^2, l_f = 5 lambda_C, frozen phase).
import numpy as np
from scipy.integrate import solve_ivp
from primordial_background import fond, gV, tosc
kap=10.0; lf=5.0
def jac(psi,A,h=1e-7):
    Jm=np.zeros((2,2))
    for j,e in enumerate([h,1j*h]):
        d=(gV(psi+e,A)-gV(psi-e,A))/(2*h); Jm[:,j]=[d.real,d.imag]
    return Jm
def amplification(sol,A,kosc,ressort,ti=1e-3,tend=200.0):
    best=0
    for kind in ('amplitude','phase'):
        y=sol.sol(ti); psi=y[0]+1j*y[1]; dpsi=y[2]+1j*y[3]
        d0,dd0=(psi,dpsi) if kind=='amplitude' else (1j*psi,1j*dpsi)
        coef=lambda kp:1+(kap/(1+(kp*lf)**2)**2 if ressort else 0.0)
        def rhs(t,z):
            yb=sol.sol(t); a=(t/tosc)**0.5; kp=kosc/a
            return np.concatenate([z[2:],-jac(yb[0]+1j*yb[1],A)@z[:2]-1.5/t*z[2:]-coef(kp)*kp**2*z[:2]])
        ts=np.geomspace(ti,tend,600)
        s2=solve_ivp(rhs,(ti,tend),np.array([d0.real,d0.imag,dd0.real,dd0.imag]),t_eval=ts,method='DOP853',rtol=1e-8,atol=1e-14)
        R=[]
        for q,zz in zip(s2.t,s2.y.T):
            yb=sol.sol(q); kp=kosc/(q/tosc)**0.5; w2=1+coef(kp)*kp**2
            R.append(np.sqrt(zz[2]**2+zz[3]**2+w2*(zz[0]**2+zz[1]**2))/np.sqrt(yb[2]**2+yb[3]**2+yb[0]**2+yb[1]**2))
        R=np.array(R); best=max(best,np.log(R.max()/R[0]))
    return best
if __name__=='__main__':
    rng=np.random.default_rng(9261); phases=rng.uniform(0,2*np.pi,6); ks=np.geomspace(1e-2,1e2,9)
    for A in [0.3,1.0]:
        sols=[fond(A,th,tend=200.0) for th in phases]
        for r in (False,True):
            a=np.array([[amplification(s,A,k,r) for k in ks] for s in sols])
            print(f"A={A} spring={'yes' if r else 'no'} : ln(amplification) max = {a.max():.2f} ; per k : {np.round(a.max(0),2).tolist()}")
