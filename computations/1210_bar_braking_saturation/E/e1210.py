"""1210 (E): analytic saturation of bar braking by the supported charge (MW, spherical model)."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

G = 4.30091e-6          # kpc (km/s)^2 / Msun
A0 = 3493.0             # (km/s)^2/kpc  (a0 = 1.132e-10 m/s^2)
Ob = 35.5; m = 2; W = m*Ob   # forcing frequency, km/s/kpc
GYR = 1.0227            # 1 km/s/kpc = 1.0227 /Gyr

# --- MW baryons (McMillan-2017-like), spherical enclosed mass ---
def M_hern(r, M=0.92e10, a=0.6): return M*r*r/(r+a)**2
def M_expdisc(r, M, Rd):   # spherical-equivalent enclosed mass of an exponential disc
    x = r/Rd; return M*(1 - (1+x)*np.exp(-x))
def Mb(r): return M_hern(r) + M_expdisc(r, 3.5e10, 2.5) + M_expdisc(r, 1.05e10, 3.0) + M_expdisc(r, 1.2e10, 4.0)
def gb(r): return G*Mb(r)/r**2

# --- law: V'(q) = gb ---
def Vp(p): return 2*p*((1 - p/A0)**-0.5 - 1)
def Vpp(p): return 2*((1 - p/A0)**-0.5 - 1) + (p/A0)*(1 - p/A0)**-1.5
def V(p): return quad(Vp, 0, p)[0]
VA0 = 5/3*A0**2
def q0(r): return brentq(lambda p: Vp(p) - gb(r), 1e-12, A0*(1-1e-15))
def s_of(r, h=1e-4):
    f = lambda x: x*x*q0(x)
    return (f(r*(1+h)) - f(r*(1-h)))/(2*r*h)/r**2
def om_perp(r): q = q0(r); return np.sqrt(s_of(r)*Vp(q)/q)
def om_par(r):  q = q0(r); return np.sqrt(s_of(r)*Vpp(q))

print("Q0 calibration (1179 table A=0: w_perp 169/111/63/42, w_par 419/267/129/77)")
for r in [2, 4, 6.6, 9]:
    print(f"  r={r:4}: q0/a0={q0(r)/A0:.3f}  w_perp={om_perp(r):6.1f}  w_par={om_par(r):6.1f}  rho_c={s_of(r)/(4*np.pi*G):.3e} Msun/kpc^3")
Rp = brentq(lambda r: om_perp(r) - W, 0.5, 30); Rl = brentq(lambda r: om_par(r) - W, 0.5, 40)
print(f"  resonances (omega = {W}): R_perp = {Rp:.2f} kpc, R_par = {Rl:.2f} kpc")

def eps_perp(r): q = q0(r); return (VA0 - V(q))/s_of(r)
def eps_par(r):  q = q0(r); return (VA0 - V(q) - Vp(q)*(A0 - q))/s_of(r)
def dMdOmega(r, omf, h=1e-3):
    rho = s_of(r)/(4*np.pi*G); dMdr = 4*np.pi*r*r*rho
    dwdr = (omf(r*(1+h)) - omf(r*(1-h)))/(2*r*h)
    return dMdr*m/abs(dwdr)        # dR/dOmega_b = m/|dw/dR|

# angular forcing distributions (quadrupole sin^2(theta) e^{2i phi})
th = np.linspace(0, np.pi, 4001); wts = np.sin(th)            # d(cos theta) measure
f_perp = 4*np.sin(th)**2*(1 + np.cos(th)**2)                    # tangential |F|^2 shape
f_par = np.sin(th)**4                                           # radial |F|^2 shape
def avg(x): return np.trapezoid(x*wts, th)/np.trapezoid(wts, th)

def selfconsistent(Lam, Olin, f):
    fb = avg(f)
    g = lambda O: avg(np.minimum(Olin*f/(fb*O), Lam)) - 1
    if Lam <= 1: return 0.0
    if g(Olin) >= -1e-12: return Olin
    return brentq(g, 1e-8*Olin, Olin)

for label, R, epsf, omf, Olins, f in [("perp", Rp, eps_perp, om_perp, (94, 101), f_perp),
                                      ("par",  Rl, eps_par,  om_par,  (3.7, 4.8), f_par)]:
    e = epsf(R); dMdO = dMdOmega(R, omf)
    print(f"\n{label}: R={R:.2f} kpc  q0/a0={q0(R)/A0:.3f}  eps_max={e:.3e} (km/s)^2  dM/dOmega={dMdO:.3e} Msun/(km/s/kpc)")
    for I in [5e10, 1e11, 2e11]:
        Lam = e*dMdO/(I*Ob)
        res = [selfconsistent(Lam, O, f) for O in Olins]
        print(f"  I_bar={I:.0e}: Lambda={Lam:.3f}  self-consistent |Omega_dot| for Olin={Olins}: {[round(x,2) for x in res]}")
