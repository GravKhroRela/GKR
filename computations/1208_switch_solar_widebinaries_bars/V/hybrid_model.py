"""Independent construction of the hybrid constitutive law (dossier 1208, verifier V).

G(y) = 3 int_0^{1/3} D (D - sqrt(D^2 + y^2)) dD  (closed form below)
F(y) = y^2/2 + G(y)
W_t(z) = min_y [F(y) + (z - y)^2 / 2]   (Moreau envelope, parameter 1)
Active phase: g_N = 12 a0 W_t'(a / (6 a0)).
Partially frozen phase (from E_hyb with alpha = 2, eta = 1):
g_N = (1 - lam) a + lam * 12 a0 W_t'(a/(6 a0)).
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

A0 = 1.2e-10  # m/s^2

def G_closed(y):
    y = np.abs(y)
    return 1.0/27.0 - (1.0/9.0 + y**2)**1.5 + y**3

def G_quad(y):
    return 3*quad(lambda d: d*(d - np.sqrt(d*d + y*y)), 0, 1/3, epsabs=1e-14, epsrel=1e-12)[0]

def F(y):
    return 0.5*y**2 + G_closed(y)

def dF(y):
    return y - 3*y*np.sqrt(1/9 + y**2) + 3*y*np.abs(y)

def d2F(y):
    s = np.sqrt(1/9 + y**2)
    return 1 - 3*s - 3*y**2/s + 6*np.abs(y)

def prox(z):
    """y* solving y + F'(y) = z (unique since F convex: F'' >= 0 checked)."""
    if z == 0:
        return 0.0
    hi = abs(z) + 1.0
    f = lambda y: y + dF(y) - z
    return brentq(f, -hi, hi, xtol=1e-15, rtol=1e-15, maxiter=500)

def Wt(z):
    y = prox(z)
    return F(y) + 0.5*(z - y)**2

def dWt(z):
    # Moreau envelope derivative: z - prox(z)
    return z - prox(z)

def gN_of_a(a, lam=1.0, a0=A0):
    """Newtonian (baryonic) acceleration producing total acceleration a."""
    return (1 - lam)*a + lam*12*a0*dWt(a/(6*a0))

def mu(a, lam=1.0, a0=A0):
    return gN_of_a(a, lam, a0)/a

def a_of_gN(gN, lam=1.0, a0=A0):
    f = lambda a: gN_of_a(a, lam, a0) - gN
    lo = 1e-6*min(gN, np.sqrt(gN*a0))
    hi = gN + 10*a0 + 10*np.sqrt(gN*a0)
    return brentq(f, lo, hi, xtol=1e-30, rtol=1e-14, maxiter=500)

def logslope_mu(a, lam=1.0, a0=A0, h=1e-5):
    return (np.log(mu(a*np.exp(h), lam, a0)) - np.log(mu(a*np.exp(-h), lam, a0)))/(2*h)

# comparison interpolating functions (mu as function of total acceleration x = a/a0)
def mu_simple(x):
    return x/(1 + x)

def nu_mcgaugh(y):
    return 1/(1 - np.exp(-np.sqrt(y)))

def mu_mcgaugh(x):
    """mu(x) for the RAR/McGaugh function: solve x = nu(y) y, mu = y/x."""
    f = lambda y: nu_mcgaugh(y)*y - x
    y = brentq(f, 1e-12, x + 1, xtol=1e-15, rtol=1e-14)
    return y/x

def logslope(fun, x, h=1e-5):
    return (np.log(fun(x*np.exp(h))) - np.log(fun(x*np.exp(-h))))/(2*h)

if __name__ == "__main__":
    print("=== Checks of the constitutive law ===")
    for y in [0.0, 0.01, 0.1, 0.3, 1.0, 3.0]:
        print(f"G({y}) closed = {G_closed(y): .12e}  quad = {G_quad(y): .12e}")
    ys = np.linspace(-5, 5, 20001)
    print("min F''(y) on [-5,5] =", d2F(ys).min(), " (>=0 -> F convex, prox unique)")
    print("small y: F'(y)/(3 y|y|) at y=1e-3:", dF(1e-3)/(3e-6))
    print("large y: F'(y) - (y - 1/6) at y=100:", dF(100.0) - (100 - 1/6))
    print("W_t''(0) numeric:", (dWt(1e-4) - dWt(-1e-4))/2e-4)
    # asymptotic constant of W_t: W - (z^2/4 - z/12)
    for z in [10, 100, 1000]:
        print(f"z={z}: W_t - (z^2/4 - z/12) = {Wt(z) - (z*z/4 - z/12):.8f}; W_t' - (z-1/6)/2 = {dWt(z) - (z - 1/6)/2:.3e}")
    print("\n=== a(g_N), lam = 1 ===")
    print(" gN/a0      a/a0        (a-gN)/a0   a/sqrt(gN a0)   mu")
    for x in [1e-4, 1e-3, 1e-2, 0.1, 1, 10, 100, 1e3, 1e4, 1e5]:
        a = a_of_gN(x*A0)
        print(f"{x:9.1e} {a/A0:11.5e} {(a - x*A0)/A0:11.6f} {a/np.sqrt(x*A0*A0):12.6f}  {mu(a):.6f}")
