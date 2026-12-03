"""V-838 : plateau des lentilles au-dela de R200. Ecrit par V, aucun E/ lu.
Modeles L, H1, H2, Lambda ; DeltaSigma projete (sphere tronquee a 20 Mpc) + terme a deux halos."""
import sys, os
HERE = 'calculs/838_plateau_lentilles/V'
sys.path.insert(0, HERE)
import numpy as np
from scipy.integrate import quad
import vbase as vb
import v837cos as cs

G, MS = vb.G, vb.MS
PC = 3.0857e16; MPC = 3.0857e22
ZL = 0.22
RMAX = 20 * MPC
SIG = MS / PC**2          # 1 Msun/pc^2 en kg/m^2

DIR = 'donnees/donnees_astro/contenu/06_lentilles_brouwer_mistele/brouwer/'


# ------------------------------------------------------------ donnees
def load_rar(stem):
    d = np.loadtxt(DIR + stem + '_Nobins.txt')
    x = d[:, 0]; esd = d[:, 1] / d[:, 4]
    cc = np.loadtxt(DIR + stem + '_covmatrix.txt')
    n = len(x); C = np.full((n, n), np.nan)
    for r in cc:
        i = int(np.argmin(np.abs(np.log(x / r[2])))); j = int(np.argmin(np.abs(np.log(x / r[3]))))
        assert abs(np.log(x[i] / r[2])) < 1e-3 and abs(np.log(x[j] / r[3])) < 1e-3
        C[i, j] = r[4] / r[6]
    assert not np.isnan(C).any()
    return x, esd, C


def load_fig3():
    dat = [np.loadtxt(DIR + f'Fig-3_Lensing-rotation-curves_Massbin-{k}.txt') for k in range(1, 5)]
    cc = np.loadtxt(DIR + 'Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt')
    mins = sorted(set(cc[:, 0])); Rb = [d[:, 0] for d in dat]
    nb = [len(r) for r in Rb]; off = np.cumsum([0] + nb)

    def idx(mv, r):
        k = [i for i, m in enumerate(mins) if np.isclose(m, mv)][0]
        j = int(np.argmin(np.abs(np.log(Rb[k] / r)))); assert abs(np.log(Rb[k][j] / r)) < 1e-3
        return off[k] + j
    N = off[-1]; C = np.full((N, N), np.nan)
    for row in cc:
        C[idx(row[0], row[2]), idx(row[1], row[3])] = row[4] / row[6]
    assert not np.isnan(C).any()
    R = np.concatenate(Rb); esd = np.concatenate([d[:, 1] / d[:, 4] for d in dat])
    return R, esd, C, np.repeat(np.arange(4), nb)


def chi2(model, esd, C, sel=None):
    if sel is None: sel = np.ones(len(esd), bool)
    r = (esd - model)[sel]
    return float(r @ np.linalg.solve(C[np.ix_(sel, sel)], r))


# ------------------------------------------------------------ halo
def halo(Mgal):
    Ms = Mgal / 1.3
    M200 = vb.moster_M200(Ms); c = 10**vb.logc_DM(M200)
    return vb.NFW(M200, c)          # R200 sur rho_crit(0)


def M_loi(r, Mgal):
    gb = G * Mgal * MS / r**2
    return vb.g_loi(gb) * r**2 / G


def Mfun(model, Mgal, H):
    if model == 'L':
        return lambda r: M_loi(r, Mgal)
    if model == 'Lam':
        return lambda r: Mgal * MS + H.M(r)
    k = {'H1': 1.0, 'H2': 2.0}[model]
    Rw = k * H.R200
    Mw = M_loi(np.array([Rw]), Mgal)[0]; MNw = H.M(np.array([Rw]))[0]

    def f(r):
        r = np.asarray(r, float)
        return np.where(r <= Rw, M_loi(r, Mgal), Mw + H.M(r) - MNw)
    f.Rw = Rw
    return f


# ------------------------------------------------------------ projection
_xg, _wg = np.polynomial.legendre.leggauss(48)


def _gl(fun, a, b, npiece):
    e = np.linspace(a, b, npiece + 1); s = 0.0
    for lo, hi in zip(e[:-1], e[1:]):
        t = 0.5 * (hi - lo) * _xg + 0.5 * (hi + lo)
        s += 0.5 * (hi - lo) * np.sum(_wg * fun(t))
    return s


def Mcyl(R, Mf, Rw=None):
    """masse dans le cylindre de rayon R, sphere tronquee a RMAX.
    M_cyl = M(rmax)(1 - sqrt(1-R^2/rmax^2)) + int_0^T M(R cosh t)/cosh^2 t dt"""
    T = np.arccosh(RMAX / R)
    Mmax = Mf(np.array([RMAX]))[0]
    out = Mmax * (1 - np.sqrt(1 - (R / RMAX)**2))
    g = lambda t: Mf(R * np.cosh(t)) / np.cosh(t)**2
    cuts = [0.0]
    if Rw is not None and Rw > R: cuts.append(np.arccosh(Rw / R))
    cuts.append(T)
    for a, b in zip(cuts[:-1], cuts[1:]):
        out += _gl(g, a, b, 40)
    return out


def DSigma(R, Mf, Rw=None, h=2e-3):
    """DeltaSigma en Msun/pc^2 ; R en m"""
    out = []
    for r in np.atleast_1d(R):
        m0 = Mcyl(r, Mf, Rw)
        mp = [Mcyl(r * np.exp(s * h), Mf, Rw) for s in (-2, -1, 1, 2)]
        dM = (mp[0] - 8 * mp[1] + 8 * mp[2] - mp[3]) / (12 * h)   # dM/dlnR
        Sig = dM / (2 * np.pi * r**2)
        out.append((m0 / (np.pi * r**2) - Sig) / SIG)
    return np.array(out)


# ------------------------------------------------------------ deux halos
D22 = cs.DL(ZL)


def Pk(k):  # Mpc^3, z=0
    return cs.Anorm * k**cs.ns * cs.T(k)**2


def xi_lin(r):  # r comobile Mpc, z = ZL
    f = lambda k: Pk(k) * k
    v = quad(f, 1e-7, np.inf, weight='sin', wvar=r, limlst=200)[0]
    return D22**2 * v / (2 * np.pi**2 * r)


_rx = np.geomspace(1e-4, 200 * 1.5, 500)
_xx = np.array([xi_lin(r) for r in _rx])


def xi_i(r):
    r = np.asarray(r, float)
    return np.interp(np.log(r), np.log(_rx), _xx, left=_xx[0], right=0.0)


def w_proj(Rc, pimax=100.0):
    """w(R) = 2 int_0^pimax xi(sqrt(R^2+pi^2)) dpi, comobile Mpc ; sub. pi = R sinh u"""
    um = np.arcsinh(pimax / Rc)
    return 2 * _gl(lambda u: xi_i(Rc * np.cosh(u)) * Rc * np.cosh(u), 0.0, um, 60)


_Rw = np.geomspace(1e-4, 30.0, 400)
_ww = np.array([w_proj(r) for r in _Rw])


def wbar(Rc):
    # 2/R^2 int_0^R w R' dR' ; w ~ cste en dessous de 1e-4 Mpc
    s = 0.5 * _ww[0] * _Rw[0]**2
    m = _Rw <= Rc
    rr = np.append(_Rw[m], Rc); ww = np.append(_ww[m], np.interp(np.log(Rc), np.log(_Rw), _ww))
    s += np.trapezoid(ww * rr**2, np.log(rr))
    return 2 * s / Rc**2


RHOM0 = cs.Om * cs.rhoc0   # kg/m^3, comobile


def DS2h_unit(R_phys_m):
    """DeltaSigma_2h pour b = 1, Msun/pc^2 physiques. R comobile = (1+z) R physique ;
    Sigma physique = (1+z)^2 Sigma comobile."""
    out = []
    for r in np.atleast_1d(R_phys_m):
        Rc = r / MPC * (1 + ZL)
        w = np.interp(np.log(Rc), np.log(_Rw), _ww)
        out.append((1 + ZL)**2 * RHOM0 * (wbar(Rc) - w) * MPC / SIG)
    return np.array(out)


def DS2h_unit_naif(R_phys_m):
    """variante d'information : rho_m(0) et R physique pris comme comobile, sans (1+z)^2"""
    out = []
    for r in np.atleast_1d(R_phys_m):
        Rc = r / MPC
        w = np.interp(np.log(Rc), np.log(_Rw), _ww)
        out.append(RHOM0 * (wbar(Rc) - w) * MPC / SIG)
    return np.array(out)


# Sheth-Tormen
def b_ST(M200, z=ZL):
    RL = (3 * M200 * MS / (4 * np.pi * RHOM0))**(1 / 3) / MPC
    nu = cs.dc / (cs.sigR(RL) * cs.DL(z))
    a, p, dc = cs.aST, cs.pST, cs.dc
    return 1 + (a * nu**2 - 1) / dc + 2 * p / (dc * (1 + (a * nu**2)**p)), nu
