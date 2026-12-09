"""Permissive variant (V, 1094): pressure only in the NR phase (c_s=0 before z_nr, i.e. the
radiation-like phase is ignored and the field is treated as CDM there). Gives the largest kappa_max."""
import numpy as np
from scipy.optimize import brentq
import t2_growth as G

def cs2_nr(a, kappa):
    v = 1.5*G.H0**2*G.Oc/a**3*kappa
    return np.where(v > G.c**2/3, 0.0, v)
G.cs2 = cs2_nr

def kh(kk):
    return G.khalf(kk*G.KPC2, z_i=1e8, kmax=1e5)/G.h
for kk in [1e-1, 1e-2, 1e-4, 1e-6]:
    print(f"kappa={kk:.0e}: k1/2(NR-only)={kh(kk):.3f} h/Mpc", flush=True)
l = brentq(lambda l: kh(10**l)-40., -9, -3, xtol=2e-3)
print(f"kappa_max (NR-only, permissive) = {10**l:.2e} kpc^2")
