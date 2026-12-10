"""Dossier 1107 - verifier V. Planck 2018 cosmology, z-dependent thresholds, pre-infall NFW."""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1103/V")
sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import core
from core import G, SIGS, RHOBAR, Obj
from prof import GNFW, read_table

H0 = 67.36; h = H0 / 100; OM = 0.3153; OL = 1 - OM      # Planck 2018 TT,TE,EE+lowE+lensing
KMS_KPC_GYR = 1.0227                                    # 1 km/s/kpc = 1.0227 /Gyr
RHOCRIT0 = 277.5 * h**2                                 # Msun/kpc^3
K_U = 6.1e12
K1 = np.pi * SIGS**2 / (2 * G)

def E2(z): return OM * (1 + z)**3 + OL
def lookback(z):
    f = lambda x: 1 / ((1 + x) * np.sqrt(E2(x)))
    return quad(f, 0, z)[0] / (H0 / 1000 * KMS_KPC_GYR)   # Gyr
def z_of_lookback(t): return brentq(lambda z: lookback(z) - t, 0, 50)
def age0(): return lookback(1e4)

def thr_coex(z):
    """coexistence threshold in units of rhobar_c(z): 12.55/4.99/3.89 at z=0/1/inf (protocol).
    Shape E^2/(1+z)^3 with endpoints fixed: 3.89 + 8.66/(1+z)^3  (gives 4.97 at z=1)."""
    return 3.89 + 8.66 / (1 + z)**3
def thr_birth(z): return 2 * thr_coex(z)
def rhobar(z): return RHOBAR * (1 + z)**3
def Dpen(z): return thr_birth(z) * rhobar(z) * SIGS**2

def c_DM14(M200, z):
    """Dutton & Maccio 2014, NFW, 200c: log c = a + b log(M/1e12 h^-1 Msun)."""
    b = -0.101 + 0.026 * z
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * z**1.21)
    return 10**(a + b * np.log10(M200 * h / 1e12))

def nfw_at(M200, z, c=None):
    rc = RHOCRIT0 * E2(z)
    r200 = (3 * M200 / (4 * np.pi * 200 * rc))**(1 / 3)
    c = c_DM14(M200, z) if c is None else c
    rs = r200 / c
    m = np.log(1 + c) - c / (1 + c)
    rhos = M200 / (4 * np.pi * rs**3 * m)
    return GNFW(rhos, rs, 1.0), r200, c

def edge(p, z):
    rw = thr_coex(z) * rhobar(z)
    return brentq(lambda r: p.rho(r) - rw, 1e-3 * p.rs, 1e4 * p.rs)

def make(p, R, z, n=500, relaxed=True):
    core.DPEN = Dpen(z)               # Obj reads module-level DPEN
    r = np.concatenate([[0.0], np.geomspace(1e-4 * min(p.rs, R), R, n)])
    rho = np.zeros_like(r); rho[1:] = p.rho(r[1:]); rho[0] = rho[1]
    q = np.zeros_like(r); q[1:] = G * p.M(r[1:]) / r[1:]**2
    o = Obj(r, rho, q, "", relaxed)
    o.z = z
    return o

def vmax(p):
    r = np.geomspace(1e-2 * p.rs, 10 * p.rs, 4000)
    return np.max(np.sqrt(G * p.M(r) / r))

def vinf(K): return np.sqrt(K / K1)
