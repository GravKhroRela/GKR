"""V-1207 core: hybrid (khronon alpha=2, six rotors) RAR function, SPARC loader,
halo models (NFW / Burkert / coreNFW), stellar-to-halo mass relations.
Independent implementation by V (does not read dossier_1207/E)."""
import os
import glob
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import quad

SPARC = "/home/claude/depot_gkr/data/sparc"
A0 = 1.2e-10                      # m/s^2, reference a0 for cuts
KMS2_KPC = 1e6 / 3.0856776e19     # (km/s)^2/kpc -> m/s^2
G_SI = 6.674e-11
MSUN = 1.98847e30
KPC = 3.0856776e19
H = 0.7
RHO_CRIT = 3 * (100 * H * 1e3 / 3.0856776e22) ** 2 / (8 * np.pi * G_SI)  # kg/m^3
FB = 0.157  # cosmic baryon fraction Omega_b/Omega_m (Planck-like)


# ---------------------------------------------------------------- hybrid model
def G_closed(y):
    return 1.0 / 27 - (1.0 / 9 + y * y) ** 1.5 + np.abs(y) ** 3


def G_quad(y):
    return 3 * quad(lambda d: d * (d - np.sqrt(d * d + y * y)), 0, 1.0 / 3)[0]


def Fp(y):   # F'(y) = y + G'(y)
    return y - 3 * y * np.sqrt(1.0 / 9 + y * y) + 3 * y * np.abs(y)


def z_of_y(y):  # stationarity of F(y) + (z-y)^2/2 : z = y + F'(y)
    return y + Fp(y)


def Wt_brute(z, n=400001, span=20.0):
    y = np.linspace(-span, span, n)
    F = 0.5 * y * y + G_closed(y)
    return np.min(F + 0.5 * (z - y) ** 2)


# parametric table: x = g_N/a_rot = 12 F'(y), u = a/a_rot = 6 z(y)
_y = np.logspace(-9, 8, 300001)
_x = 12 * Fp(_y)
_u = 6 * z_of_y(_y)
assert np.all(np.diff(_x) > 0) and np.all(np.diff(_u) > 0)
_lx, _lu = np.log(_x), np.log(_u)


def a_of_gN(gN, arot):
    """observed acceleration a given Newtonian g_N (both m/s^2)."""
    x = np.asarray(gN, float) / arot
    lx = np.log(x)
    if np.any(lx < _lx[0]) or np.any(lx > _lx[-1]):
        raise ValueError("g_N/a_rot outside interpolation table")
    return arot * np.exp(np.interp(lx, _lx, _lu))


def a_exact(gN, arot):
    x = gN / arot
    y = brentq(lambda t: 12 * Fp(t) - x, 1e-12, 1e4)
    return arot * 6 * z_of_y(y)


def slope(gN, arot, h=1e-4):
    """d ln a / d ln g_N"""
    return (np.log(a_of_gN(gN * np.exp(h), arot)) - np.log(a_of_gN(gN * np.exp(-h), arot))) / (2 * h)


# ---------------------------------------------------------------- SPARC
def load_table():
    rows = {}
    lines = open(os.path.join(SPARC, "SPARC_Lelli2016c.mrt")).read().splitlines()
    start = max(i for i, l in enumerate(lines) if l.startswith("----")) + 1
    for l in lines[start:]:
        t = l.split()
        if len(t) < 18:
            continue
        rows[t[0]] = dict(Inc=float(t[5]), L36=float(t[7]) * 1e9, MHI=float(t[13]) * 1e9,
                          Rdisk=float(t[11]), Q=int(t[17]), D=float(t[2]))
    return rows


def load_points(Yd=0.5, Yb=0.7):
    tab = load_table()
    out = []
    for fn in sorted(glob.glob(os.path.join(SPARC, "rotmod", "*_rotmod.dat"))):
        name = os.path.basename(fn).replace("_rotmod.dat", "")
        m = tab[name]
        if m["Q"] > 2 or m["Inc"] < 30:
            continue
        d = np.loadtxt(fn, comments="#", ndmin=2)
        R, V, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
        ok = (R > 0) & (V > 0) & (eV / V < 0.1)
        gbar = (Vg * np.abs(Vg) + Yd * Vd ** 2 + Yb * Vb ** 2) / R * KMS2_KPC
        gobs = V ** 2 / R * KMS2_KPC
        ok &= gbar > 0
        for i in np.where(ok)[0]:
            out.append((name, R[i], gobs[i], gbar[i], 2 / np.log(10) * eV[i] / V[i]))
    names = np.array([o[0] for o in out])
    arr = np.array([o[1:] for o in out])
    return names, arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3], tab


# ---------------------------------------------------------------- likelihood
def negloglike(arot, sint, gN, gobs, sobs):
    r = np.log10(gobs) - np.log10(a_of_gN(gN, arot))
    s2 = sobs ** 2 + sint ** 2
    return 0.5 * np.sum(r * r / s2 + np.log(2 * np.pi * s2))


def fit(gN, gobs, sobs):
    best = None
    for la in np.linspace(-10.4, -9.6, 33):
        for si in np.linspace(0.05, 0.4, 36):
            v = negloglike(10 ** la, si, gN, gobs, sobs)
            if best is None or v < best[0]:
                best = (v, la, si)
    from scipy.optimize import minimize
    def obj(p):
        if not (-13.0 <= p[0] <= -9.0):
            return 1e30
        return negloglike(10 ** p[0], abs(p[1]), gN, gobs, sobs)
    res = minimize(obj,
                   [best[1], best[2]], method="Nelder-Mead",
                   options=dict(xatol=1e-6, fatol=1e-8, maxiter=4000))
    return 10 ** res.x[0], abs(res.x[1]), -res.fun


# ---------------------------------------------------------------- SHMR
MOSTER = dict(M1=11.590, N=0.0351, beta=1.376, gamma=0.608)          # Moster+13 Table 1, z=0
BEHROOZI = dict(le=-1.777, lM1=11.514, alpha=-1.412, delta=3.508, gamma=0.316)  # Behroozi+13, z=0


def mstar_moster(Mh):
    M1 = 10 ** MOSTER["M1"]
    return Mh * 2 * MOSTER["N"] / ((Mh / M1) ** (-MOSTER["beta"]) + (Mh / M1) ** MOSTER["gamma"])


def mh_moster(Ms):
    return 10 ** brentq(lambda lm: np.log10(mstar_moster(10 ** lm)) - np.log10(Ms), 8.0, 16.0)


def _fB(x):
    p = BEHROOZI
    return -np.log10(10 ** (p["alpha"] * x) + 1) + p["delta"] * np.log10(1 + np.exp(x)) ** p["gamma"] / (1 + np.exp(10 ** (-x)))


def mstar_behroozi(Mvir):
    p = BEHROOZI
    return 10 ** (p["le"] + p["lM1"] + _fB(np.log10(Mvir) - p["lM1"]) - _fB(0.0))


def mh_behroozi(Ms):
    return 10 ** brentq(lambda lm: np.log10(mstar_behroozi(10 ** lm)) - np.log10(Ms), 8.0, 16.0)


# ---------------------------------------------------------------- halos
def c200_dm14(M200):
    return 10 ** (0.905 - 0.101 * np.log10(M200 * H / 1e12))


def r200_kpc(M200):
    return (3 * M200 * MSUN / (4 * np.pi * 200 * RHO_CRIT)) ** (1 / 3) / KPC


def mu_nfw(x):
    return np.log1p(x) - x / (1 + x)


def mvir_to_m200(Mvir, Dvir=97.0):
    """Bryan-Norman Mvir (Delta=97 rho_c, Om=0.27, z=0) -> M200c, with NFW of DM14 concentration."""
    M = Mvir
    for _ in range(50):
        c = c200_dm14(M)
        rs = r200_kpc(M) / c
        rho_s = M / (4 * np.pi * rs ** 3 * mu_nfw(c))          # Msun/kpc^3 normalization
        rhoc_kpc = RHO_CRIT * KPC ** 3 / MSUN
        rv = brentq(lambda r: 4 * np.pi * rho_s * rs ** 3 * mu_nfw(r / rs) - Dvir * rhoc_kpc * 4 / 3 * np.pi * r ** 3,
                    1e-3 * rs, 1e3 * rs)
        Mv_of_M = 4 * np.pi * rho_s * rs ** 3 * mu_nfw(rv / rs)
        Mnew = M * Mvir / Mv_of_M
        if abs(Mnew / M - 1) < 1e-8:
            break
        M = Mnew
    return M


def menc_nfw(r, M200, c):
    R2 = r200_kpc(M200)
    rs = R2 / c
    return M200 * mu_nfw(r / rs) / mu_nfw(c)


def menc_burkert(r, M200, r0):
    R2 = r200_kpc(M200)

    def mu(x):
        return np.log(1 + x * x) + 2 * np.log(1 + x) - 2 * np.arctan(x)
    return M200 * mu(r / r0) / mu(R2 / r0)


def menc_corenfw(r, M200, c, rc, n=1.0):
    return menc_nfw(r, M200, c) * np.tanh(r / rc) ** n


def g_of_menc(M, r_kpc):
    return G_SI * M * MSUN / (r_kpc * KPC) ** 2
