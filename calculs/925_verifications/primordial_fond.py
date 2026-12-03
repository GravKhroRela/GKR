# Dossier 925 (V1) — genèse de type Affleck--Dine, champ homogène canonique (coefficient radial 1 + gamma = 1), ère radiative.
# Unités m = 1, psi = Psi/(m^{1/4} M_UV^{3/4}) ; minimum induit psi_min(t_osc) = 0,766 ; t_osc = 1,5 (3H = m).
import numpy as np
from scipy.integrate import solve_ivp
psimin_osc=0.766; tosc=1.5
psimin=lambda t: psimin_osc*(1.5/t)**0.25
def gV(psi,A): return psi+10*abs(psi)**8*psi+2*A*np.conj(psi)**5
def en(y,A):
    psi=y[0]+1j*y[1]; return np.array([0.5*(y[2]**2+y[3]**2),0.5*abs(psi)**2,abs(psi)**10,(A/3)*np.real(psi**6)])
def fond(A,th0,t0=1e-6,tend=300.0):
    def rhs(t,y):
        g=gV(y[0]+1j*y[1],A); H=0.5/t; return [y[2],y[3],-g.real-3*H*y[2],-g.imag-3*H*y[3]]
    r0=psimin(t0)
    return solve_ivp(rhs,(t0,tend),[r0*np.cos(th0),r0*np.sin(th0),0,0],method='DOP853',rtol=1e-10,atol=1e-14,dense_output=True)
def frac(sol,A,tc):
    tt=np.linspace(tc,tc+2*np.pi,200); e=np.array([en(sol.sol(q),A) for q in tt])
    return np.mean(e[:,2]+np.abs(e[:,3]))/np.mean(e.sum(1))
if __name__=='__main__':
    rng=np.random.default_rng(925); phases=rng.uniform(0,2*np.pi,60)
    for A in [0.3,1.0]:
        nc=[];eps=[];fr=[];tb=[]
        for th in phases:
            sol=fond(A,th); y=sol.y[:,-1]; E=en(y,A).sum()
            nc.append(E*(300/tosc)**1.5/psimin_osc**2); eps.append(abs(y[0]*y[3]-y[1]*y[2])/E)
            fr.append(frac(sol,A,tosc))
            tb.append(next((tc/tosc for tc in np.arange(tosc,60,0.25) if frac(sol,A,tc)<1e-3),np.nan))
        nc=np.array(nc); print(f"A={A}: n_c/(m|Psi_min|^2) médiane={np.median(nc):.3f} [5-95 %: {np.percentile(nc,5):.3f}-{np.percentile(nc,95):.3f}] | "
              f"epsilon médiane={np.median(eps):.3f} max={max(eps):.3f} | part non quadratique à T_osc {min(fr)*100:.3f}-{max(fr)*100:.3f} % | "
              f"sous 1e-3 avant {np.nanmax(tb):.2f} t_osc")
