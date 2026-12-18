"""1208 (E): switch window, Solar System, wide binaries for the khronon + rotors hybrid."""
import glob, os
import numpy as np
from scipy.optimize import brentq

A0 = 1.2e-10; KPC = 3.0857e19; conv = 1e6/KPC; AU = 1.496e11; GMsun = 1.32712e20
DATA = "/home/claude/depot_gkr/data/sparc"

def Gp(y): return -3*y*np.sqrt(1/9 + y*y) + 3*y*abs(y)
def Wtp(z):
    hi = max(1.0, 2*abs(z))
    y = brentq(lambda y: 2*y + Gp(y) - z, -hi, hi, xtol=1e-15, rtol=1e-15)
    return z - y
gN_of_a = lambda a: 12*Wtp(a/6)          # a, gN in units of a0 (a_rot = a0, eta = 1)

# Q1: max g_bar in SPARC
gmax = []
for f in glob.glob(f"{DATA}/rotmod/*_rotmod.dat"):
    d = np.loadtxt(f); R, V, eV, Vg, Vd, Vb = d[:, :6].T
    gb = (Vg*np.abs(Vg) + 0.5*Vd**2 + 0.7*Vb**2)/np.where(R > 0, R, np.inf)*conv/A0
    gmax.append(gb.max())
gmax = np.array(gmax)
print(f"Q1: SPARC max g_bar/a0: median {np.median(gmax):.1f}, 95% {np.percentile(gmax,95):.1f}, max {gmax.max():.1f}")
for name, r in [("Earth 1 AU", 1), ("Saturn 9.54 AU", 9.54), ("Neptune 30.1 AU", 30.1), ("100 AU", 100)]:
    print(f"   {name}: g_sun/a0 = {GMsun/(r*AU)**2/A0:.3e}")
print(f"   lambda needed at Saturn for residual < 1e-14 m/s^2: < {1e-14/A0:.1e}")
for th in [1e3, 1e4, 1e5]:
    print(f"   threshold {th:.0e} a0 -> solar frozen-bubble radius {np.sqrt(GMsun/(th*A0))/AU:.0f} AU")

# Q3: EFE for wide binaries, AQUAL-type mu(a) = gN(a)/a
def mu_h(a): return gN_of_a(a)/a
def nu_simple(x): return 0.5 + np.sqrt(0.25 + 1/x)                       # g = nu(gN) gN
def nu_mcg(x): return 1/(1 - np.exp(-np.sqrt(x)))
def mu_from_nu(nuf, a):                                                   # mu(a) with a = nu(gN) gN
    gN = brentq(lambda g: nuf(g)*g - a, 1e-8, 1e4); return gN/a
ae = 1.8
for label, muf in [("hybrid", mu_h),
                   ("simple", lambda a: mu_from_nu(nu_simple, a)),
                   ("McGaugh", lambda a: mu_from_nu(nu_mcg, a))]:
    h = 1e-4
    mu = muf(ae); L = (np.log(muf(ae*(1+h))) - np.log(muf(ae*(1-h))))/(np.log(1+h) - np.log(1-h))
    print(f"Q3 {label:8s}: mu_e={mu:.4f}  L_e={L:.4f}  boost range [{1/(mu*(1+L)):.3f}, {1/mu:.3f}]")
