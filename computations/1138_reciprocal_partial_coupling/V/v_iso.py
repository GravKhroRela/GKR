"""Option A sensitivity: isothermal (constant sigma) charge vs exact-law profile.
Units a0 = r_M = V_f = 1. Point-mass baryons. Integrate outward from r0 with law initial data."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def Vp(p): return 2.0*p*((1.0-p)**-0.5-1.0)
def U1p(p): return p+Vp(p)
def q_of_gb(gb): return brentq(lambda q: Vp(q)-gb, 0.0, 1-1e-15, xtol=1e-15)

k = np.sqrt(0.8)
def law(x):
    gb = 1/x**2; q = q_of_gb(gb); h=1e-6*x
    qp = (q_of_gb(1/(x+h)**2)-q_of_gb(1/(x-h)**2))/(2*h)
    return gb, q, qp + 2*q/x
for r0 in [3.0, 10.0]:
    gb0, q0, rho0 = law(r0)
    for fac in [0.97, 1.0, 1.03, 1.10]:
        # required local sigma^2 from Jeans in near-power-law regime is ~ value from v_optA; use it times fac
        s2req = {3.0: 0.126, 10.0: 0.107}[r0]
        s2 = fac*s2req
        def rhs(x, y):
            M, lnrho = y
            qq = min(M/x**2, 0.999999)
            w = 1/x**2 + qq - k*U1p(k*qq)
            return [x*x*np.exp(lnrho), -w/s2]
        sol = solve_ivp(rhs, [r0, 1000], [q0*r0**2, np.log(rho0)], rtol=1e-10, atol=1e-14, dense_output=True)
        out=[]
        for x in [r0, 2*r0, 5*r0, 10*r0, 30*r0, 100*r0 if 100*r0<=1000 else 1000]:
            M = sol.sol(x)[0]; g = (1+M)/x**2
            gl = 1/x**2 + q_of_gb(1/x**2)
            out.append(f"{x:g}:{g/gl-1:+.3f}")
        print(f"r0={r0} sigma^2 = {fac:.2f} x {s2req} -> g/g_law-1: "+" ".join(out))
