"""Final T2 scan (V, 1094): start z_i = max(1e8, 30 z_nr); kappa_max for k1/2 = 40 h/Mpc."""
import numpy as np
from scipy.optimize import brentq
import t2_growth as G

def znr(kap):
    a_nr = (1.5*G.H0**2*G.Oc*kap/(G.CAP*G.c**2))**(1/3)
    return 1/a_nr - 1

def kh(kap_kpc2, **kw):
    kap = kap_kpc2*G.KPC2
    zi = max(1e8, 30*znr(kap))
    return G.khalf(kap, z_i=zi, kmax=1e4, **kw)/G.h

for cap in [1/3, 1/9]:
    G.CAP = cap
    print(f"=== cap c_s^2 <= {cap:.3f} c^2 ===", flush=True)
    for kk in [1e-1, 1e-2, 1e-4, 1e-6, 1e-8, 1e-9, 1e-10]:
        print(f"kappa={kk:.0e} kpc2  z_nr={znr(kk*G.KPC2):.2e}  k1/2={kh(kk):.3f} h/Mpc", flush=True)
    f = lambda l: kh(10**l) - 40.
    l = brentq(f, -11, -7, xtol=2e-3)
    kmax = 10**l
    print(f"kappa_max = {kmax:.2e} kpc^2 (sqrt = {np.sqrt(kmax)*3.086e19*1e3/3.086e19:.3e} pc), z_nr={znr(kmax*G.KPC2):.2e}", flush=True)
    print(f"  check z=5 & baryons smooth: k1/2(z=5)={kh(kmax, z_f=5.):.2f}, smooth={kh(kmax, mode='smooth'):.2f}", flush=True)
G.CAP = 1/3
for kk in [1e-1]:
    kap = kk*G.KPC2
    a_nr = 1/(1+znr(kap))
    frac = G.Oc*a_nr**-3/(G.Or*a_nr**-4)
    print(f"kappa={kk}: rho_psi/rho_r at z_nr = {frac:.3e}, DeltaNeff ~ {frac*(1+3.046*0.2271)/0.2271:.3f}")
