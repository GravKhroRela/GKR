"""lib1254 -- V (dossier 1254). Constants, rotor law, partial-activity equilibrium,
data loaders (Mistele+24 circular velocities, Brouwer+21 KiDS-1000 ESD), ESD forward model.
Written by V for 1254; independent of E/ (never read).

Units: kpc, km/s, Msun.  x = q/a0 , y = g_b/a0.
Rotor law (v27, lambda = 1):  V'(x) = y,  V'(x) = 2x[(1-x)^(-1/2) - 1].
Partial activity lambda (v27 energy  [lam V(q) - (1-lam)^2 q^2/2 - g_b q]/4piG):
    lam V'(x) - (1-lam)^2 x = y        (static, cold charge at rest).
"""
import numpy as np

A0_SI = 1.132e-10
KPC_M = 3.0856775814913673e19
KMS2_PER_KPC_SI = 1e6 / KPC_M
A0 = A0_SI / KMS2_PER_KPC_SI          # (km/s)^2/kpc  ~ 3493
G = 4.30091e-6                         # kpc (km/s)^2/Msun
PC_PER_KPC = 1e3

UD = '/home/claude/gkr/dossier_1254/V/untrusted/'


def Vp(x):
    x = np.asarray(x, float)
    return 2.0 * x * (1.0 / np.sqrt(1.0 - x) - 1.0)


def Vpp(x):
    s = np.sqrt(1.0 - np.asarray(x, float))
    return 1.0 / s + 1.0 / s ** 3 - 2.0


def x_partial(y, lam, n=200):
    """Stable root x of lam*Vp(x) - (1-lam)^2 x = y (lam in (0,1]); bisection in s=sqrt(1-x)."""
    y = np.asarray(y, float) * np.ones(np.broadcast(y, lam).shape)
    lam = np.asarray(lam, float) * np.ones(y.shape)
    e = (1 - lam) ** 2
    # f(x) = lam Vp - e x - y ; f increasing beyond x where lam Vpp = e ; start bracket at that point
    lo = np.zeros(y.shape); hi = np.ones(y.shape) * (1 - 1e-16)
    # find x_min of f (where lam*Vpp(x)=e) by bisection, f is decreasing before it
    a = np.zeros(y.shape); b = hi.copy()
    for _ in range(100):
        m = 0.5 * (a + b)
        g = lam * Vpp(m) - e
        a = np.where(g < 0, m, a); b = np.where(g >= 0, m, b)
    lo = 0.5 * (a + b)
    for _ in range(n):
        m = 0.5 * (lo + hi)
        f = lam * Vp(m) - e * m - y
        lo = np.where(f < 0, m, lo); hi = np.where(f >= 0, m, hi)
    return 0.5 * (lo + hi)


def x_law(y):
    return x_partial(y, 1.0)


def lam_from_xy(x, y):
    """Solve lam*Vp(x) - (1-lam)^2 x = y for lam in [0,1] given x=q/a0 (data) and y.
    Quadratic: x lam^2 - (Vp+2x) lam + (x+y) = 0. Returns nan if no root in [0,1]."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    v = Vp(np.clip(x, 0, 1 - 1e-15))
    A = x; B = -(v + 2 * x); C = x + y
    disc = B * B - 4 * A * C
    out = np.full(x.shape, np.nan)
    ok = (disc >= 0) & (x > 0)
    r1 = np.where(ok, (-B - np.sqrt(np.where(ok, disc, 0))) / (2 * A + 1e-300), np.nan)
    good = ok & (r1 >= 0) & (r1 <= 1 + 1e-12)
    out[good] = np.minimum(r1[good], 1.0)
    return out


# ---------------- data loaders ----------------
def load_mistele():
    fn = UD + 'mistele24_mrt/apjlad54b0t1_mrt_copy_depot.txt'
    rows = []
    for L in open(fn).read().splitlines():
        if not (L.startswith('All') or L.startswith('LTG') or L.startswith('ETG')):
            continue
        if len(L) < 33:
            continue
        sample = L[0:24].strip()
        R = float(L[25:32])

        def fld(a, b):
            s = L[a - 1:b].strip() if len(L) >= a else ''
            return float(s) if s else np.nan
        vals = [fld(34 + 7 * i, 39 + 7 * i) for i in range(12)]
        rows.append((sample, R, vals))
    return rows


def mistele_bin(rows, sample, b):
    R, V, es, ey = [], [], [], []
    for s, r, v in rows:
        if s != sample:
            continue
        Vc, a, c = v[3 * (b - 1)], v[3 * (b - 1) + 1], v[3 * (b - 1) + 2]
        if np.isfinite(Vc):
            R.append(r); V.append(Vc); es.append(a); ey.append(c)
    return np.array(R), np.array(V), np.array(es), np.array(ey)


# published M_b,eff (log10 Msun), Mistele+24 BTFR tables (R<1000 kpc), from arXiv source
MB_EFF = {'All': [10.11, 10.66, 10.96, 11.29], 'LTG': [10.08, 10.66, 10.95, 11.23],
          'ETG': [np.nan, 10.68, 10.97, 11.30]}
VFLAT = {'All': [(135.8, 9.6), (175.3, 9.3), (211.0, 6.6), (259.4, 5.1)]}


def load_brouwer_fig3():
    d = UD + 'brouwer21/'
    R = None; esd = []; err = []
    for b in range(1, 5):
        a = np.loadtxt(d + f'Fig-3_Lensing-rotation-curves_Massbin-{b}.txt', comments='#')
        R = a[:, 0] * 1e3     # kpc
        esd.append(a[:, 1] / a[:, 4]); err.append(a[:, 3] / a[:, 4])
    c = np.loadtxt(d + 'Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt', comments='#')
    mins = np.unique(c[:, 0]); n = len(R)
    Rv = np.unique(c[:, 2])
    C = np.zeros((4 * n, 4 * n))
    for row in c:
        m = int(np.argmin(np.abs(mins - row[0]))); k = int(np.argmin(np.abs(mins - row[1])))
        i = int(np.argmin(np.abs(Rv - row[2]))); j = int(np.argmin(np.abs(Rv - row[3])))
        C[m * n + i, k * n + j] = row[4] / row[6]
    return R, np.array(esd), np.array(err), C, mins


# ---------------- ESD forward model ----------------
class ESDModel:
    """Point-mass baryons M_b plus spherical charge with enclosed mass Mc(r) given on a log grid.
    Returns Delta Sigma(R) in Msun/pc^2.  DeltaSigma = Mcyl(<R)/(pi R^2) - Sigma(R)."""

    def __init__(self, rmin=0.5, rmax=3e4, n=1400):
        self.r = np.logspace(np.log10(rmin), np.log10(rmax), n)

    def esd(self, Rk, Mb, Mc_of_r):
        r = self.r
        Mc = Mc_of_r(r)
        dM = np.gradient(Mc, r)
        rho = np.maximum(dM, 0) / (4 * np.pi * r ** 2)     # Msun/kpc^3
        out = []
        for R in np.atleast_1d(Rk):
            # Sigma(R) = 2 int_R^inf rho r dr / sqrt(r^2-R^2) ; substitute r = R cosh t
            t = np.linspace(0, np.arccosh(r[-1] / R), 4000)
            rr = R * np.cosh(t)
            rh = np.interp(np.log(rr), np.log(r), rho)
            Sig = 2 * np.trapezoid(rh * R * np.cosh(t), t)
            # Mcyl(<R) = Mc(R) + int_R^inf 4 pi r^2 rho [1 - sqrt(1-R^2/r^2)] dr
            m = r > R
            w = 4 * np.pi * r[m] ** 2 * rho[m] * (1 - np.sqrt(1 - (R / r[m]) ** 2))
            Mcyl = np.interp(R, r, Mc) + np.trapezoid(w, r[m])
            Sbar = Mcyl / (np.pi * R ** 2)
            out.append((Sbar - Sig + Mb / (np.pi * R ** 2)) / PC_PER_KPC ** 2)
        return np.array(out)


def Mc_law(Mb, r):
    """Enclosed charge mass of the law around a point mass (lambda=1, unlimited inventory)."""
    y = G * Mb / r ** 2 / A0
    return x_law(y) * A0 * r ** 2 / G


def Mc_wall(Mb, Rw, mode, r):
    """Charge = law inside Rw; outside: 'kep' nothing more; 'nfw' rho ~ r^-3 tail continuous at Rw;
    'law' unchanged (equivalent to no wall)."""
    M = Mc_law(Mb, r)
    if mode == 'law':
        return M
    Mw = Mc_law(Mb, np.array([Rw]))[0]
    h = 1e-3 * Rw
    rho_w = (Mc_law(Mb, np.array([Rw + h]))[0] - Mc_law(Mb, np.array([Rw - h]))[0]) / (2 * h) / (4 * np.pi * Rw ** 2)
    out = M.copy()
    o = r > Rw
    if mode == 'kep':
        out[o] = Mw
    elif mode == 'nfw':
        out[o] = Mw + 4 * np.pi * rho_w * Rw ** 3 * np.log(r[o] / Rw)
    return out
