"""Common constants for verifier V, dossier 1212 (SI units unless stated)."""
import numpy as np

c = 2.99792458e8          # m/s
G = 6.67430e-11           # SI
hbar = 1.054571817e-34
Msun = 1.98892e30
kpc = 3.0856776e19
Mpc = 1e3 * kpc
yr = 3.15576e7

H0_kms = 67.7
H0 = H0_kms * 1e3 / Mpc   # 1/s
h = H0_kms / 100
OM_C, OM_M = 0.26, 0.31
OM_R = 4.18e-5 / h**2     # photons + 3 massless nu
OM_L = 1 - OM_M - OM_R
RHO_CRIT0 = 3 * H0**2 / (8 * np.pi * G)

SIG = 248e3               # sigma_* (m/s)
KU = 4e29                 # J/m (v26 table)
P = c**4 / (8 * np.pi * G)   # J/m
GAMMA = 1e-7              # L_TPsi weight
A0 = 1.132e-10            # m/s^2

def E2(z):
    return OM_M * (1 + z)**3 + OM_R * (1 + z)**4 + OM_L

def H(z):
    return H0 * np.sqrt(E2(z))

def rho_c_bar(z):
    return OM_C * RHO_CRIT0 * (1 + z)**3

def U1(p, a0=A0):
    """script-U_1(p) (= 4 pi G U_1), units of acceleration^2. inf for p > a0."""
    p = np.asarray(p, float)
    out = np.full_like(p, np.inf)
    ok = p <= a0
    s = np.sqrt(1 - p[ok] / a0)
    out[ok] = p[ok]**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)
    return out
