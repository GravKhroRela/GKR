"""V 1196 -- common constants and the degeneracy parameter n*lambda^3.

Independent verifier code. Units: rho in Msun/kpc^3, sigma in km/s, m in eV.
"""
import numpy as np

G = 4.30091e-6          # kpc (km/s)^2 / Msun
RHO_CRIT = 136.0        # Msun/kpc^3 (h = 0.7)
H_PL = 6.62607e-34      # J s
EV = 1.602177e-19       # J
MSUN = 1.989e30         # kg
KPC = 3.0857e19         # m
C_LIGHT = 299792458.0   # m/s
ZETA32 = 2.612          # Bose threshold

# Moster 2013, z = 0
LOGM1, N_MOS, BETA, GAMMA = 11.590, 0.0351, 1.376, 0.608

DATA = "/home/claude/depot_gkr/data"


def nl3(rho, sigma, m_eV):
    """n lambda^3 with n = rho/m, lambda = h / (sqrt(2 pi) m sigma)."""
    rho = np.asarray(rho, float)
    sigma = np.asarray(sigma, float)
    m_kg = m_eV * EV / C_LIGHT**2
    n = rho * MSUN / KPC**3 / m_kg
    lam = H_PL / (np.sqrt(2 * np.pi) * m_kg * sigma * 1e3)
    return n * lam**3


def m_crit(nl3_at_m0, m0):
    """Mass at which n lambda^3 = 2.612, given its value at m0 (n lambda^3 ~ m^-4)."""
    return m0 * (np.asarray(nl3_at_m0, float) / ZETA32) ** 0.25


# ---------------------------------------------------------------- NFW helpers
def mu(x):
    return np.log1p(x) - x / (1 + x)


def nfw_from_Delta(M, Delta, c):
    """Return (rs, rhos, rDelta) of an NFW halo of mass M inside overdensity Delta*rho_crit."""
    r = (3 * M / (4 * np.pi * Delta * RHO_CRIT)) ** (1 / 3)
    rs = r / c
    rhos = M / (4 * np.pi * rs**3 * mu(c))
    return rs, rhos, r


def nfw_rho(r, rs, rhos):
    x = r / rs
    return rhos / (x * (1 + x) ** 2)


def nfw_mass(r, rs, rhos):
    return 4 * np.pi * rhos * rs**3 * mu(r / rs)


def nfw_rDelta(rs, rhos, Delta):
    """Radius where the mean enclosed density = Delta*rho_crit (bisection in log r)."""
    from scipy.optimize import brentq
    f = lambda lr: np.log(nfw_mass(np.exp(lr), rs, rhos) /
                          (4 / 3 * np.pi * np.exp(lr) ** 3 * Delta * RHO_CRIT))
    lr = brentq(f, np.log(rs * 1e-4), np.log(rs * 1e4))
    return np.exp(lr)


def c200_DM14(M200):
    return 10 ** (0.905 - 0.101 * np.log10(M200 / (1e12 / 0.7)))


def moster_mstar(M200):
    x = M200 / 10**LOGM1
    return 2 * N_MOS * M200 / (x ** (-BETA) + x ** GAMMA)


def moster_invert(Mstar):
    from scipy.optimize import brentq
    f = lambda lm: np.log10(moster_mstar(10**lm)) - np.log10(Mstar)
    return 10 ** brentq(f, 6.0, 17.0)
