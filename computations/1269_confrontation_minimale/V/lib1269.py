"""Dossier 1269 -- verificateur V. Bibliotheque commune (ecrite pour 1269 ; reprend, en les recopiant,
des fonctions des dossiers V 1136, 1254 et 1265, lus en lecture seule).

Unites : kpc, km/s, Msun (G = 4.30091e-6 kpc (km/s)^2/Msun) sauf mention SI.
Loi : V'(q) = g_b avec V'(p) = 2p[(1-p/a0)^(-1/2) - 1] (charge froide au repos, cohesion negligee) ;
parametre t : q = a0 t(2-t), g_b = 2 a0 t^2 (2-t)/(1-t).  Champ total g = g_b + q.
Degenerescence D = rho lambda_T^3/m, lambda_T = h/(m s sqrt(2 pi)) ; condensat si D >= zeta(3/2) = 2.612.
"""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6
A0_SI = 1.132e-10
KPC = 3.0856775814913673e19
A0 = A0_SI / (1e6 / KPC)          # (km/s)^2/kpc ~ 3493
ZETA32 = 2.6124
H_SI = 6.62607015e-34
HBAR = 1.054571817e-34
C_SI = 2.99792458e8
EVKG = 1.78266192e-36
EVJ = 1.602176634e-19
MSUN = 1.98892e30
MSUN_KPC3 = MSUN / KPC ** 3
H0 = 67.4
h = H0 / 100
RHO_CRIT = 3 * (H0 / 1e3) ** 2 / (8 * np.pi * G)    # Msun/kpc^3
OM, OC, OB = 0.315, 0.264, 0.0493
KMS_KPC_GYR = 1.0227                                 # 1 km/s = 1.0227 kpc/Gyr

SPARC = "/home/claude/depot_gkr/data/sparc"
UD1254 = "/home/claude/gkr/dossier_1254/V/untrusted/"


# ------------------------------------------------------------------ loi
def Vp(x):
    x = np.asarray(x, float)
    return 2.0 * x * (1.0 / np.sqrt(1.0 - x) - 1.0)


def Vpp(x):
    s = np.sqrt(1.0 - np.asarray(x, float))
    return 1.0 / s + 1.0 / s ** 3 - 2.0


def x_law(y, n=120):
    """x = q/a0 tel que V'(x) = y = g_b/a0 (bissection vectorisee sur t)."""
    y = np.atleast_1d(np.asarray(y, float))
    lo = np.zeros_like(y); hi = np.ones_like(y) * (1 - 1e-15)
    for _ in range(n):
        t = 0.5 * (lo + hi)
        f = 2 * t * t * (2 - t) / (1 - t) - y
        lo = np.where(f < 0, t, lo); hi = np.where(f >= 0, t, hi)
    t = 0.5 * (lo + hi)
    out = t * (2 - t)
    return np.where(y > 0, out, 0.0)


def g_law(gb):
    """champ total de la loi (memes unites que gb)."""
    gb = np.asarray(gb, float)
    return gb + A0 * x_law(gb / A0)


def g_simple(gb):
    """fonction 'simple' de MOND, pour comparaison."""
    gb = np.asarray(gb, float)
    return 0.5 * gb + np.sqrt(0.25 * gb ** 2 + A0 * gb)


def law_point(Mb, r):
    """Baryons ponctuels : q, rho_loi (Msun/kpc^3), M_c(<r), V_c."""
    r = np.atleast_1d(np.asarray(r, float))
    gb = G * Mb / r ** 2
    q = A0 * x_law(gb / A0)
    eps = 1e-4
    qp = A0 * x_law(G * Mb / (r * (1 + eps)) ** 2 / A0)
    qm = A0 * x_law(G * Mb / (r * (1 - eps)) ** 2 / A0)
    s = (np.log(qp) - np.log(qm)) / (np.log(1 + eps) - np.log(1 - eps))
    rho = q / (4 * np.pi * G * r) * (2 + s)
    Mc = q * r ** 2 / G
    Vc = np.sqrt((gb + q) * r)
    return q, rho, Mc, Vc


def Vf(Mb):
    return (G * Mb * A0) ** 0.25


# ------------------------------------------------------------------ degenerescence
def lam_T(s_kms, m_ev):
    return H_SI / (m_ev * EVKG * s_kms * 1e3 * np.sqrt(2 * np.pi))


def degeneracy(rho, s_kms, m_ev):
    return rho * MSUN_KPC3 / (m_ev * EVKG) * lam_T(s_kms, m_ev) ** 3


def rho_sat(s_kms, m_ev):
    return ZETA32 * m_ev * EVKG / lam_T(s_kms, m_ev) ** 3 / MSUN_KPC3


def r_front(Mb, m_ev, s_kms=None, rmin=0.5, rmax=1e5):
    """Frontiere de coherence : rho_loi(r) = rho_sat(s), s = V_f/sqrt2 par defaut."""
    if s_kms is None:
        s_kms = Vf(Mb) / np.sqrt(2)
    rs = rho_sat(s_kms, m_ev)
    f = lambda lr: np.log(law_point(Mb, np.exp(lr))[1][0] / rs)
    a, b = np.log(rmin), np.log(rmax)
    if f(b) > 0:
        return np.inf
    if f(a) < 0:
        return 0.0
    return np.exp(brentq(f, a, b, xtol=1e-8))


def r_front_deep(Vf_kms, m_ev, s_kms=None):
    """Regime profond : rho = Vf^2/(4 pi G r^2) = rho_sat(s)."""
    if s_kms is None:
        s_kms = Vf_kms / np.sqrt(2)
    return np.sqrt(Vf_kms ** 2 / (4 * np.pi * G * rho_sat(s_kms, m_ev)))


# ------------------------------------------------------------------ halos (relations de memoire, non verifiees)
def moster_mstar(M200):
    N, M1, b, g = 0.0351, 10 ** 11.59, 1.376, 0.608
    return M200 * 2 * N / ((M200 / M1) ** (-b) + (M200 / M1) ** g)


def M200_of_Mstar(Ms):
    f = lambda lm: np.log(moster_mstar(10 ** lm) / Ms)
    return 10 ** brentq(f, 8.0, 16.5)


def conc(M200):
    return 10 ** (0.905 - 0.101 * np.log10(M200 * h / 1e12))


def r200(M200):
    return (3 * M200 / (4 * np.pi * 200 * RHO_CRIT)) ** (1 / 3)


def mu(x):
    return np.log(1 + x) - x / (1 + x)


def nfw_M(M200, r):
    c = conc(M200); rs = r200(M200) / c
    return M200 * mu(r / rs) / mu(c)


def nfw_rho(M200, r):
    c = conc(M200); R = r200(M200); rs = R / c
    rho_s = M200 / (4 * np.pi * rs ** 3 * mu(c))
    x = r / rs
    return rho_s / (x * (1 + x) ** 2)


def V200(M200):
    return np.sqrt(G * M200 / r200(M200))


# ------------------------------------------------------------------ SPARC
def sparc_table():
    tab = {}
    lines = open(SPARC + "/SPARC_Lelli2016c.mrt").read().splitlines()
    for ln in lines[98:]:
        f = ln.split()
        if len(f) < 18 or ln.startswith("-"):
            continue
        tab[f[0]] = dict(D=float(f[2]), fD=int(f[4]), inc=float(f[5]), L36=float(f[7]),
                         MHI=float(f[13]), Vflat=float(f[15]), eVflat=float(f[16]), Q=int(f[17]))
    return tab


def sparc_curve(name):
    return np.loadtxt(SPARC + "/rotmod/" + name + "_rotmod.dat")


# ------------------------------------------------------------------ lentilles (chargeurs recopies de lib1254)
def load_mistele():
    fn = UD1254 + 'mistele24_mrt/apjlad54b0t1_mrt_copy_depot.txt'
    rows = []
    for L in open(fn).read().splitlines():
        if not (L.startswith('All') or L.startswith('LTG') or L.startswith('ETG')):
            continue
        if len(L) < 33:
            continue
        sample = L[0:24].strip(); R = float(L[25:32])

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


MB_EFF = {'All': [10.11, 10.66, 10.96, 11.29]}   # Mistele+24 (source arXiv, via 1254)


def load_brouwer_fig3():
    d = UD1254 + 'brouwer21/'
    R = None; esd = []; err = []
    for b in range(1, 5):
        a = np.loadtxt(d + f'Fig-3_Lensing-rotation-curves_Massbin-{b}.txt', comments='#')
        R = a[:, 0] * 1e3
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


class ESDModel:
    """Masse totale M(<r) spherique -> Delta Sigma(R) (Msun/pc^2). Recopie de lib1254 (point + charge)."""

    def __init__(self, rmin=0.5, rmax=3e4, n=1400):
        self.r = np.logspace(np.log10(rmin), np.log10(rmax), n)

    def esd(self, Rk, Mb, Mc_of_r):
        r = self.r
        Mc = Mc_of_r(r)
        dM = np.gradient(Mc, r)
        rho = np.maximum(dM, 0) / (4 * np.pi * r ** 2)
        out = []
        for R in np.atleast_1d(Rk):
            t = np.linspace(0, np.arccosh(r[-1] / R), 3000)
            rr = R * np.cosh(t)
            rh = np.interp(np.log(rr), np.log(r), rho)
            Sig = 2 * np.trapezoid(rh * R * np.cosh(t), t)
            m = r > R
            w = 4 * np.pi * r[m] ** 2 * rho[m] * (1 - np.sqrt(1 - (R / r[m]) ** 2))
            Mcyl = np.interp(R, r, Mc) + np.trapezoid(w, r[m])
            out.append((Mcyl / (np.pi * R ** 2) - Sig + Mb / (np.pi * R ** 2)) / 1e6)
        return np.array(out)
