"""Dossier 1137, verifier V: initial conditions.

Host: frozen collisionless charge = (1 - f_b) NFW (Dutton-Maccio c200, z = 0.25), Gaussian taper
beyond 2 R200, in equilibrium (isotropic Eddington DF) in the potential of charge + in-situ BCG seed
(Hernquist, (1 - f_ex) M*).  Multi-mass sampling: particles drawn from f(E) w(E), mass ∝ 1/w(E),
w(E) = (max(r_E, r_lo)/r_hi)^-alpha capped at 1, where Psi(r_E) = E.

Satellites: Hernquist stars (R_e from Shen+03 early-type relation) + charge:
  'law'  : GKR law, V'(q) = g_b, M_ph(<r) = r^2 q / G (q = field carried by the charge)
  'nfw'  : cuspy NFW subhalo (Moster+13 halo mass, DM14 concentration), truncated
  'none' : no charge
Units kpc, km/s, Msun; time unit kpc/(km/s) = 0.97779 Gyr.
"""
import sys
import json
import numpy as np
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
sys.path.insert(0, '.')
from model1130 import NFW, Hernquist, FB, G, c200_dm14, rho_crit

A0 = 3493.0
TU = 0.977792  # Gyr per kpc/(km/s)
NR = 2000      # profile table points (log r)
RTAB = np.logspace(-3, np.log10(3e3), NR)


# ------------------------------------------------------------------ law
def q_of_gb(gb):
    """Solve V'(q) = g_b with q = a0 t(2-t), g_b = 2 a0 t^2 (2-t)/(1-t). Vectorised by bisection."""
    gb = np.asarray(gb, float)
    lo = np.zeros_like(gb)
    hi = np.ones_like(gb) * (1 - 1e-15)
    for _ in range(80):
        t = 0.5 * (lo + hi)
        f = 2 * A0 * t * t * (2 - t) / (1 - t) - gb
        hi = np.where(f > 0, t, hi)
        lo = np.where(f > 0, lo, t)
    t = 0.5 * (lo + hi)
    return A0 * t * (2 - t)


def Vp(p):
    return 2 * p * ((1 - p / A0) ** -0.5 - 1)


# ------------------------------------------------------------------ satellites
def re_shen(Ms):
    """Shen et al. 2003 early types: R_e = 2.88e-6 M*^0.56 kpc (h=0.7)."""
    return 2.88e-6 * Ms ** 0.56


def moster_Ms(Mh):
    """Moster+13, z = 0."""
    M1, N, b, g = 10 ** 11.59, 0.0351, 1.376, 0.608
    return 2 * N * Mh / ((Mh / M1) ** -b + (Mh / M1) ** g)


def halo_of_Ms(Ms):
    return 10 ** brentq(lambda l: np.log10(moster_Ms(10 ** l) / Ms), 10, 16)


def sat_tables(Ms, kind, z=0.25):
    """Return M_star(<r), M_charge(<r) on RTAB (untruncated)."""
    st = Hernquist(Ms, re_shen(Ms))
    Mst = st.M(RTAB)
    if kind == 'none':
        Mch = np.zeros_like(RTAB)
    elif kind == 'law':
        gb = G * Mst / RTAB ** 2
        q = q_of_gb(gb)
        Mch = RTAB ** 2 * q / G
    elif kind == 'nfw':
        Mh = halo_of_Ms(Ms)
        h = NFW((1 - FB) * Mh, c=c200_dm14(Mh, z), z=z)
        # charge = (1 - f_b) of the subhalo NFW, same scale radius as total halo
        hh = NFW(Mh, c=c200_dm14(Mh, z), z=z)
        Mch = (1 - FB) * hh.M(RTAB)
    else:
        raise ValueError(kind)
    return Mst, Mch


# ------------------------------------------------------------------ host DF
def host_profiles(M200, Mseed, Re_seed):
    halo = NFW(M200)
    seed = Hernquist(Mseed, Re_seed)
    rg = np.logspace(-4, np.log10(40 * halo.r200), 6000)
    rt = 2 * halo.r200
    rho = (1 - FB) * halo.rho(rg) * np.exp(-(rg / rt) ** 2)
    lr = np.log(rg)
    dM = 4 * np.pi * rg ** 3 * rho
    Mc = np.concatenate([[0], np.cumsum(0.5 * (dM[1:] + dM[:-1]) * np.diff(lr))])
    Mc += 4 * np.pi * rho[0] * rg[0] ** 3 / (3 - 1)  # inner rho ~ r^-1 piece
    dP = 4 * np.pi * rg ** 2 * rho
    outer = np.concatenate([np.cumsum((0.5 * (dP[1:] + dP[:-1]) * np.diff(lr))[::-1])[::-1], [0]])
    psi_c = G * Mc / rg + G * outer
    psi_s = G * Mseed / (rg + seed.a)
    psi = psi_c + psi_s
    return dict(halo=halo, seed=seed, rg=rg, rho=rho, Mc=Mc, psi=psi, rt=rt)


def eddington(P, nE=3000):
    rg, rho, psi = P['rg'], P['rho'], P['psi']
    # rho(psi): psi decreasing with r
    x = np.log(psi[::-1])         # increasing
    y = np.log(rho[::-1] + 1e-300)
    sp = CubicSpline(x, y)
    def drho_dpsi(ps):
        lp = np.log(ps)
        return np.exp(sp(lp)) * sp(lp, 1) / ps
    psimin, psimax = psi[-1], psi[0]
    E = np.exp(np.linspace(np.log(psimin * 1.0001), np.log(psimax * 0.9999), nE))
    I = np.empty(nE)
    nu = 400
    for k, e in enumerate(E):
        # I(E) = int_{psimin}^{E} rho'(psi)/sqrt(E-psi) dpsi = 2 int_0^{sqrt(E-psimin)} rho'(E-u^2) du
        um = np.sqrt(e - psimin)
        u = um * (1 - np.cos(np.linspace(0, np.pi / 2, nu)))  # cluster near 0
        ps = np.clip(e - u ** 2, psimin, psimax)
        I[k] = 2 * np.trapezoid(drho_dpsi(ps), u)
    f = np.gradient(I, E) / (np.sqrt(8) * np.pi ** 2)
    return E, f


def sample_host(P, E, f, N, alpha, r_lo, r_hi, rng):
    rg, psi = P['rg'], P['psi']
    # r_E : psi(r_E) = E
    rE = np.exp(np.interp(np.log(E), np.log(psi[::-1]), np.log(rg[::-1])))
    w = (np.maximum(rE, r_lo) / r_hi) ** -alpha
    fpos = np.clip(f, 0, None)
    # sample radii from rho_w(r) r^2 ; rho_w(r) = 4 pi int_0^psi f w sqrt(2(psi-E)) dE
    rs = np.logspace(-2.5, np.log10(4 * P['rt']), 1200)
    ps = np.interp(np.log(rs), np.log(rg), psi)
    lE = np.log(E)
    cdfE = []
    rhow = np.empty(len(rs))
    rhot = np.empty(len(rs))
    for i, p in enumerate(ps):
        m = E < p
        Ee = np.concatenate([E[m], [p]])
        g = np.concatenate([(fpos * w)[m], [0]]) * np.sqrt(2 * np.clip(p - Ee, 0, None))
        gt = np.concatenate([fpos[m], [0]]) * np.sqrt(2 * np.clip(p - Ee, 0, None))
        c = np.concatenate([[0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(Ee))])
        ct = np.concatenate([[0], np.cumsum(0.5 * (gt[1:] + gt[:-1]) * np.diff(Ee))])
        rhow[i] = 4 * np.pi * c[-1]
        rhot[i] = 4 * np.pi * ct[-1]
        cdfE.append((Ee, c / c[-1] if c[-1] > 0 else c))
    lr = np.log(rs)
    dn = 4 * np.pi * rs ** 3 * rhow
    cn = np.concatenate([[0], np.cumsum(0.5 * (dn[1:] + dn[:-1]) * np.diff(lr))])
    cn /= cn[-1]
    u = rng.random(N)
    lri = np.interp(u, cn, lr)
    r = np.exp(lri)
    idx = np.clip(np.searchsorted(lr, lri), 0, len(rs) - 1)
    En = np.empty(N)
    for i in np.unique(idx):
        sel = np.where(idx == i)[0]
        Ee, c = cdfE[i]
        En[sel] = np.interp(rng.random(len(sel)), c, Ee)
    pr = np.interp(lri, lr, np.log(ps))
    pr = np.exp(pr)
    v = np.sqrt(2 * np.clip(pr - En, 0, None))
    wi = (np.maximum(np.exp(np.interp(np.log(En), np.log(psi[::-1]), np.log(rg[::-1]))), r_lo) / r_hi) ** -alpha
    m = 1.0 / wi
    Mtot = P['Mc'][-1]
    m *= Mtot / m.sum()
    def iso(n):
        z = rng.uniform(-1, 1, n)
        ph = rng.uniform(0, 2 * np.pi, n)
        s = np.sqrt(1 - z * z)
        return np.stack([s * np.cos(ph), s * np.sin(ph), z], 1)
    x = iso(N) * r[:, None]
    vv = iso(N) * v[:, None]
    # check: rho_t from f vs input rho
    rin = np.interp(np.log(rs), np.log(rg), P['rho'])
    return x, vv, m, dict(rs=rs, rho_f=rhot, rho_in=rin)


def jacobi(Mst, Mch, R, Mh, slope):
    """r_J with r^3 = m(<r) R^3 / (M_h (3 - s))."""
    msat = Mst + Mch
    k = R ** 3 / (Mh * (3 - slope))
    h = RTAB ** 3 - k * msat
    i = np.where(h > 0)[0]
    if len(i) == 0:
        return RTAB[-1]
    i = i[0]
    if i == 0:
        return RTAB[0]
    return float(np.interp(0, [h[i - 1], h[i]], [RTAB[i - 1], RTAB[i]]))
