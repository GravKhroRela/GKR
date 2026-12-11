"""Option A (k^2 = 0.8), Hernquist a = 0.2 r_M: isotropic Eddington positivity check, numeric.
Phi_eff' = w = g_b + q - k U1'(kq) on the exact-law profile; f(E) from Eddington with
potential growing to infinity: f(E) = 1/(sqrt8 pi^2) int_E^inf rho''(phi)/sqrt(phi-E) dphi."""
import numpy as np
from scipy.optimize import brentq
def Vp(p): return 2.0*p*((1.0-p)**-0.5-1.0)
def U1p(p): return p+Vp(p)
def q_of_gb(gb): return brentq(lambda q: Vp(q)-gb, 0.0, 1-1e-15, xtol=1e-16)
for k2 in [0.8, 0.5]:
    k=np.sqrt(k2)
    lr = np.linspace(np.log(1e-4), np.log(1e5), 40000); r=np.exp(lr)
    gb = 1/(r+0.2)**2
    q = np.array([q_of_gb(x) for x in gb])
    rho = np.gradient(r*r*q, r)/r**2
    w = gb + q - k*U1p(k*q)
    phi = np.concatenate([[0], np.cumsum(0.5*(w[1:]+w[:-1])*np.diff(r))])
    # derivatives wrt phi
    d1 = np.gradient(rho, phi); d2 = np.gradient(d1, phi)
    sl = slice(50, -50)
    print(f"k^2={k2}: rho>0 {np.all(rho[sl]>0)}, drho/dphi<0 {np.all(d1[sl]<0)}, d2>0 {np.all(d2[sl]>0)}")
    # f(E) on a grid, substitution phi = E + t^2
    from scipy.interpolate import interp1d
    d2i = interp1d(phi[sl], d2[sl], bounds_error=False, fill_value=0.0)
    Es = np.quantile(phi[sl], np.linspace(0.01, 0.95, 25))
    fs=[]
    for E in Es:
        tmax = np.sqrt(phi[sl][-1]-E)
        t = np.linspace(0, tmax, 200001)
        fs.append(2*np.trapezoid(d2i(E+t*t), t)/(np.sqrt(8)*np.pi**2))
    fs=np.array(fs)
    print("   f(E)>0 on grid:", np.all(fs>0), " f decreasing:", np.all(np.diff(fs)<0))
