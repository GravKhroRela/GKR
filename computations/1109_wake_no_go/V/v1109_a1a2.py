"""Dossier 1109 - verifier V. A1 (required stiffness) and A2 (v26 terms).
Units: kpc, km/s, Msun.  MW: Hernquist bulge 1e10 (a=0.6) + exp disc 5e10 (Rd=2.6), spherical enclosed mass.
Key closed forms checked here:
  (omega_perp/Omega)^2 = (g_N/g) * (2 + dln q/dln r)/1   [exact for spherical charge, kappa=0]
  wake/drag absent in linear theory iff omega_min > V k_max = V/b_min.
"""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6
a0 = 1.132e-10*3.0857e19/1e6          # 3493 (km/s)^2/kpc

def Vp(q):  return 2*q*((1-q/a0)**-0.5 - 1)
def Vpp(q):
    t = q/a0
    return 2*((1-t)**-0.5 - 1) + t*(1-t)**-1.5
def q_of(gb): return brentq(lambda q: Vp(q)-gb, 1e-14*a0, a0*(1-1e-15))

def Mb(r):
    x = r/2.6
    return 1e10*r**2/(r+0.6)**2 + 5e10*(1-np.exp(-x)*(1+x))

def state(r):
    gb = G*Mb(r)/r**2; q = q_of(gb); g = gb+q
    h = 1e-4*r
    f = lambda rr: rr**2*q_of(G*Mb(rr)/rr**2)
    G0 = (f(r+h)-f(r-h))/(2*h)/r**2          # 4 pi G rho_c
    dlnq = r*(q_of(G*Mb(r+h)/(r+h)**2)-q_of(G*Mb(r-h)/(r-h)**2))/(2*h)/q
    npar, nperp = Vpp(q), Vp(q)/q
    Om = np.sqrt(g/r)
    return dict(gb=gb, q=q, g=g, G0=G0, npar=npar, nperp=nperp, Om=Om, V=np.sqrt(g*r),
                wp=np.sqrt(G0*nperp), wpar=np.sqrt(G0*npar), dlnq=dlnq,
                rho=G0/(4*np.pi*G))

print("=== A1: v26 stiffness vs Omega; closed form check ===")
print(" r   V    g/a0  nu_par nu_perp  w_perp/Om  closed(gN/g*(2+s))^.5  w_par/Om")
for r in [2, 5, 8, 20, 50, 100, 200]:
    s = state(r)
    cf = np.sqrt(s['gb']/s['g']*(2+s['dlnq']))
    print(f"{r:4.0f} {s['V']:5.0f} {s['g']/a0:5.2f} {s['npar']:6.3f} {s['nperp']:6.3f}"
          f"  {s['wp']/s['Om']:6.3f}  {cf:6.3f}  {s['wpar']/s['Om']:6.3f}")

print("\n=== A1: required omega_min/Omega and factor on the stiffness (nu) ===")
print("criterion omega_min >= V_rel/b_min ; factor_nu = (required/omega_perp)^2")
cases = [  # name, r, b_min, V_rel/V_c
    ("clump z~2 (disc)", 3, 0.5, 1.0), ("clump", 5, 0.5, 1.0), ("clump", 8, 1.0, 1.0),
    ("satellite", 20, 1.0, 1.0), ("satellite", 50, 1.0, 1.0), ("satellite", 50, 3.0, 1.0),
    ("LMC (b90~6)", 50, 6.0, 1.0), ("satellite", 100, 3.0, 1.0), ("satellite", 200, 3.0, 1.0)]
for name, r, b, fv in cases:
    s = state(r)
    need = fv*s['V']/b                    # rad per (kpc/(km/s))
    print(f"{name:18s} r={r:4.0f} b_min={b:3.1f}: need w/Om >= {need/s['Om']:6.1f}"
          f"   v26 w_perp/Om={s['wp']/s['Om']:.2f}  factor_omega={need/s['wp']:7.1f}"
          f"  factor_nu={(need/s['wp'])**2:9.0f}")

# bars: forcing at 2 Omega_b by a static charge; require omega_perp(r) > 2 Omega_b out to r_out
Ob = 38.0
print("\n=== A1: bars (Omega_b = 38 km/s/kpc, forcing 2 Omega_b) ===")
for r in [2, 3, 4, 5, 6, 8, 12, 16, 20]:
    s = state(r)
    print(f"r={r:3.0f}  w_perp={s['wp']:6.1f}  w_par={s['wpar']:6.1f}  2Ob={2*Ob}  "
          f"factor_nu to lift w_perp above 2Ob: {(2*Ob/s['wp'])**2:7.1f}")

print("\n=== A2: cohesion. need c_kappa = sqrt(G0 kappa) >= V  ->  kappa >= V^2/G0;"
      " core l_c^2 ~ kappa a0/(2q) ===")
for r in [5, 8, 20, 50, 100]:
    s = state(r)
    kreq = s['V']**2/s['G0']
    print(f"r={r:4.0f}: c_kappa(0.1)={np.sqrt(s['G0']*0.1):6.2f} km/s  kappa_req={kreq:9.0f} kpc^2"
          f" (x{kreq/0.1:8.0f})  l_c(kappa_req)={np.sqrt(kreq*a0/(2*s['q'])):8.0f} kpc vs r={r}")

print("\n=== A2: pressure. law needs sigma < 0.12 V (tau<0.03); subsonic needs c_s >= V ===")
for gam in [1.0, 5/3]:
    print(f"gamma={gam:.2f}: c_s,max = {np.sqrt(gam*0.03/2):.3f} V  -> missing factor {1/np.sqrt(gam*0.03/2):.1f} in c_s,"
          f" {1/(gam*0.03/2):.0f} in pressure")
