"""Core module for independent verification of dossier 1206 (SPARC RAR fits).

- Loads SPARC rotmod files and galaxy table, applies McGaugh+2016-style cuts.
- Builds the hybrid ("rotor") interpolation function from its definition:
    W_t(z) = min_y [F(y) + (z - y)^2 / 2],  F(y) = y^2/2 + G(y),
    G(y)   = 3 * int_0^{1/3} D (D - sqrt(D^2 + y^2)) dD
  model H1:  g_N = 12 a_rot W_t'(a / (6 a_rot))   (solve for a = g_obs)
  model H2:  g_N = 12 eta a_rot W_t'(a / (6 a_rot))
- Models M (McGaugh 2016) and S (simple).
"""
import glob
import os

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

DATA = "/home/claude/depot_gkr/data/sparc"
KPC_M = 3.0856775814913673e19
CONV = 1.0e6 / KPC_M  # (km/s)^2 / kpc -> m/s^2
LN10 = np.log(10.0)


# ----------------------------------------------------------------------------
# Hybrid function, built from the integral definition of G
# ----------------------------------------------------------------------------
def G_numeric(y):
    """G(y) from direct numerical quadrature of its definition."""
    f = lambda d: d * (d - np.sqrt(d * d + y * y))
    return 3.0 * quad(f, 0.0, 1.0 / 3.0, epsabs=1e-14, epsrel=1e-12)[0]


def G_closed(y):
    """Closed form: G = 1/27 - (1/9 + y^2)^{3/2} + |y|^3."""
    y = np.asarray(y, float)
    return 1.0 / 27.0 - (1.0 / 9.0 + y * y) ** 1.5 + np.abs(y) ** 3


def dG(y):
    """G'(y) = 3 y |y| - 3 y sqrt(1/9 + y^2) (written stably for large y)."""
    y = np.asarray(y, float)
    s = np.sqrt(1.0 / 9.0 + y * y)
    # |y| - s = -(1/9) / (|y| + s)
    return 3.0 * y * (-(1.0 / 9.0) / (np.abs(y) + s))


def F(y):
    return 0.5 * np.asarray(y, float) ** 2 + G_closed(y)


def dF(y):
    return np.asarray(y, float) + dG(y)


def Wt_brute(z, ny=400001, ymax=None):
    """W_t(z) by brute-force minimisation over a grid of y (check only)."""
    if ymax is None:
        ymax = max(2.0, 2.0 * abs(z) + 1.0)
    y = np.linspace(-ymax, ymax, ny)
    v = F(y) + 0.5 * (z - y) ** 2
    i = np.argmin(v)
    return v[i], y[i]


def Wt_prime(z):
    """W_t'(z) = z - y*(z), y* the minimiser (F convex => unique)."""
    # stationarity: F'(y) + y - z = 0  <=> 2y + G'(y) = z
    g = lambda y: 2.0 * y + dG(y) - z
    lo, hi = -abs(z) - 1.0, abs(z) + 1.0
    ys = brentq(g, lo, hi, xtol=1e-15, rtol=1e-14, maxiter=500)
    return z - ys


# Dimensionless table: x = g_N / (eta a_rot)  ->  u = a / a_rot.
# Parametrise by y > 0: w = W_t'(z) = F'(y*) = y + G'(y) = h(y), z = y + h(y).
# g_N/(eta a_rot) = 12 h(y) ;  a / a_rot = 6 (y + h(y)).
def _build_table():
    y = np.logspace(-9, 7, 40001)
    h = y + dG(y)
    x = 12.0 * h
    u = 6.0 * (y + h)
    ok = (x > 0) & np.isfinite(x)
    x, u = x[ok], u[ok]
    assert np.all(np.diff(x) > 0), "h(y) must be strictly increasing"
    return np.log(x), np.log(u)


_LX, _LU = _build_table()


def hybrid_u(x):
    """a/a_rot as a function of x = g_N/(eta a_rot), via log-log interpolation."""
    lx = np.log(x)
    out = np.interp(lx, _LX, _LU)
    # asymptotes outside the table (never reached in practice)
    lo = lx < _LX[0]
    hi = lx > _LX[-1]
    if np.any(lo):
        out = np.where(lo, 0.5 * lx, out)          # u = sqrt(x)
    if np.any(hi):
        out = np.where(hi, np.log(np.exp(lx) + 1.0), out)  # u = x + 1
    return np.exp(out)


def hybrid_u_exact(x):
    """Same, by root finding (for checks)."""
    w = x / 12.0
    yy = brentq(lambda y: y + dG(y) - w, 0.0, 10.0 * w + 10.0, xtol=1e-16, rtol=1e-14)
    return 6.0 * (yy + w)


# ----------------------------------------------------------------------------
# Models: log10 g_obs predicted from log10 g_bar; params in m/s^2
# ----------------------------------------------------------------------------
def model_log_gobs(name, lgbar, a, eta=1.0):
    gN = 10.0 ** lgbar
    if name in ("H1", "H2"):
        x = gN / (eta * a)
        return np.log10(a * hybrid_u(x))
    if name == "M":
        s = np.sqrt(gN / a)
        return lgbar - np.log10(-np.expm1(-s))
    if name == "S":
        return np.log10(0.5 * gN + np.sqrt(0.25 * gN * gN + gN * a))
    raise ValueError(name)


# ----------------------------------------------------------------------------
# Data
# ----------------------------------------------------------------------------
def load_table():
    tab = {}
    with open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")) as fh:
        lines = fh.readlines()
    # data lines follow the last dashed separator
    last = max(i for i, l in enumerate(lines) if l.startswith("-----"))
    for l in lines[last + 1:]:
        p = l.split()
        if len(p) < 18:
            continue
        tab[p[0]] = dict(D=float(p[2]), eD=float(p[3]), Inc=float(p[5]),
                         eInc=float(p[6]), Q=int(p[17]))
    return tab


def load_curves():
    cur = {}
    for f in sorted(glob.glob(os.path.join(DATA, "rotmod", "*_rotmod.dat"))):
        name = os.path.basename(f).replace("_rotmod.dat", "")
        d = np.loadtxt(f, comments="#")
        d = np.atleast_2d(d)
        cur[name] = d
    return cur


def select(verbose=True):
    """Apply cuts: Q<=2, Inc>=30, errV/Vobs<0.1, R>0, Vobs>0.

    Returns dict of arrays per point plus galaxy index, and a log string.
    """
    tab = load_table()
    cur = load_curves()
    log = []
    log.append(f"galaxies in table: {len(tab)}, rotmod files: {len(cur)}")
    missing = set(cur) ^ set(tab)
    log.append(f"name mismatches table/rotmod: {sorted(missing)}")
    names, gal_idx = [], []
    R, Vo, eV, Vg, Vd, Vb = [], [], [], [], [], []
    n_all = 0
    n_q = n_i = 0
    for name in sorted(cur):
        t = tab[name]
        d = cur[name]
        n_all += len(d)
        if t["Q"] > 2:
            n_q += 1
            continue
        if t["Inc"] < 30.0:
            n_i += 1
            continue
        r, vo, ev, vg, vd, vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
        m = (r > 0) & (vo > 0) & (ev / vo < 0.1)
        if not np.any(m):
            continue
        k = len(names)
        names.append(name)
        gal_idx.append(np.full(m.sum(), k))
        for L, v in zip((R, Vo, eV, Vg, Vd, Vb), (r, vo, ev, vg, vd, vb)):
            L.append(v[m])
    cat = lambda L: np.concatenate(L)
    D = dict(R=cat(R), Vobs=cat(Vo), eV=cat(eV), Vgas=cat(Vg), Vdisk=cat(Vd),
             Vbul=cat(Vb), gal=cat(gal_idx), names=names)
    log.append(f"total points (all galaxies): {n_all}")
    log.append(f"galaxies removed: Q=3: {n_q}, Inc<30 (Q<=2): {n_i}")
    log.append(f"after cuts: {len(names)} galaxies, {len(D['R'])} points")
    D["lgobs"] = np.log10(D["Vobs"] ** 2 / D["R"] * CONV)
    D["sig_obs"] = (2.0 / LN10) * D["eV"] / D["Vobs"]
    D["has_bul"] = np.array([np.any(D["Vbul"][D["gal"] == k] != 0)
                             for k in range(len(names))])
    D["neg_disk"] = int(np.sum(D["Vdisk"] < 0))
    D["neg_bul"] = int(np.sum(D["Vbul"] < 0))
    D["neg_gas"] = int(np.sum(D["Vgas"] < 0))
    log.append(f"negative Vgas: {D['neg_gas']}, negative Vdisk: {D['neg_disk']}, "
               f"negative Vbul: {D['neg_bul']}")
    if verbose:
        print("\n".join(log))
    return D, log


def gbar(D, ud, ub):
    """g_bar in m/s^2; ud, ub per point (arrays) or scalars. V|V| for all."""
    v2 = (D["Vgas"] * np.abs(D["Vgas"]) + ud * D["Vdisk"] * np.abs(D["Vdisk"])
          + ub * D["Vbul"] * np.abs(D["Vbul"]))
    return v2 / D["R"] * CONV
