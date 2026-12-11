"""Isothermal Jeans core matched to an outer frozen NFW (dossier 1130, verifier V).

Charge: rho = rho0 exp(-(Phi - Phi0)/sigma^2) for r < r1, in the potential of
charge + BCG (Hernquist).  Outer shells (r > r1) add only a constant to Phi inside.
Matching at r1: rho_iso(r1) = (1-fb) rho_NFW(r1), M_iso(r1) = (1-fb) M_NFW(r1).
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, least_squares
sys.path.insert(0, '.')
from model import G, FB, NFW, Hernquist

RG = np.logspace(-3, np.log10(3000.0), 3000)


def iso_profile(rho0, sig, bcg, rg=RG):
    """Integrate isothermal sphere; return rho(rg), M(rg)."""
    r0 = rg[0]
    def f(lr, s):
        r = np.exp(lr)
        Mc, y = s
        Ms = bcg.M(r) if bcg is not None else 0.0
        rho = rho0 * np.exp(-y)
        return [4 * np.pi * r ** 3 * rho, G * (Mc + Ms) / (sig ** 2 * r)]
    y0 = [4 * np.pi / 3 * rho0 * r0 ** 3, 0.0]
    sol = solve_ivp(f, (np.log(r0), np.log(rg[-1])), y0, t_eval=np.log(rg),
                    rtol=1e-9, atol=[1e-6, 1e-12], method='LSODA')
    Mc, y = sol.y
    return rho0 * np.exp(-y), Mc


def crossings(rho0, sig, bcg, halo, rg=RG):
    """All r where rho_iso = rho_ch(NFW); with ln(M_iso/M_ch) at each."""
    rho, M = iso_profile(rho0, sig, bcg, rg)
    rn = (1 - FB) * halo.rho(rg)
    Mn = (1 - FB) * halo.M(rg)
    d = np.log(rho) - np.log(rn)
    out = []
    idx = np.where(np.sign(d[1:]) != np.sign(d[:-1]))[0]
    for i in idx:
        t = d[i] / (d[i] - d[i + 1])
        lr = np.log(rg[i]) + t * (np.log(rg[i + 1]) - np.log(rg[i]))
        lm = np.log(M[i]) + t * (np.log(M[i + 1]) - np.log(M[i]))
        lmn = np.log(Mn[i]) + t * (np.log(Mn[i + 1]) - np.log(Mn[i]))
        out.append((np.exp(lr), lm - lmn, 'up' if d[i] < 0 else 'down'))
    return out


def solve_match(sig, bcg, halo, lrho=np.linspace(np.log(1e4), np.log(1e12), 121)):
    """Scan rho0; track crossing k; return list of solutions (rho0, r1, k, kind).
    The onset of the first pair of crossings is located by bisection and the
    region just above it is scanned finely (the root often lies there)."""
    table = [crossings(np.exp(l), sig, bcg, halo) for l in lrho]
    n2 = [len(t) >= 2 for t in table]
    if any(n2):
        j = n2.index(True)
        if j > 0:
            lo, hi = lrho[j - 1], lrho[j]
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                if len(crossings(np.exp(mid), sig, bcg, halo)) >= 2:
                    hi = mid
                else:
                    lo = mid
            fine = hi + np.concatenate([[0.0], np.logspace(-7, 0, 36)]) * (lrho[min(j + 1, len(lrho) - 1)] - hi + 1e-9)
            lrho = np.sort(np.concatenate([lrho[lrho < lo], fine[1:] if False else fine, lrho[lrho > fine[-1]]]))
            table = [crossings(np.exp(l), sig, bcg, halo) for l in lrho]
    sols = []
    kmax = max(len(t) for t in table)
    for k in range(kmax):
        for j in range(len(lrho) - 1):
            a, b = table[j], table[j + 1]
            if len(a) > k and len(b) > k and a[k][2] == b[k][2] and np.sign(a[k][1]) != np.sign(b[k][1]):
                def g(l):
                    c = crossings(np.exp(l), sig, bcg, halo)
                    if len(c) <= k:
                        return np.nan
                    return c[k][1]
                try:
                    l = brentq(g, lrho[j], lrho[j + 1], xtol=1e-6)
                except ValueError:
                    continue
                c = crossings(np.exp(l), sig, bcg, halo)[k]
                sols.append(dict(rho0=np.exp(l), r1=c[0], k=k, kind=c[2]))
    return sols


class Composite:
    def __init__(self, sol, sig, bcg, halo):
        self.r1 = sol['r1']
        self.halo, self.bcg = halo, bcg
        rho, M = iso_profile(sol['rho0'], sig, bcg)
        self.lr, self.lrho, self.lM = np.log(RG), np.log(rho), np.log(M)

    def rho(self, r):
        r = np.asarray(r, float)
        ri = np.exp(np.interp(np.log(r), self.lr, self.lrho))
        return np.where(r < self.r1, ri, (1 - FB) * self.halo.rho(r))

    def M(self, r):
        r = np.asarray(r, float)
        mi = np.exp(np.interp(np.log(r), self.lr, self.lM))
        return np.where(r < self.r1, mi, (1 - FB) * self.halo.M(r))


# ------------------------------------------------------------ fits (as 1128/V)
def fit_gnfw(rho_fn, rs, r1=3.0, r2=100.0, n=120):
    r = np.logspace(np.log10(r1), np.log10(r2), n)
    y = np.log(rho_fn(r))
    x = r / rs
    def res(p):
        return p[0] - p[1] * np.log(x) + (p[1] - 3) * np.log1p(x) - y
    best = None
    for b0 in (0.0, 0.5, 1.0, 1.8):
        s = least_squares(res, [y[n // 2], b0], bounds=([-60, -3.0], [80, 2.99]))
        if best is None or s.cost < best.cost:
            best = s
    return best.x[1], np.sqrt(np.mean(best.fun ** 2))


def fit_cnfw(rho_fn, rs, r1=3.0, r2=100.0, n=120):
    r = np.logspace(np.log10(r1), np.log10(r2), n)
    y = np.log(rho_fn(r))
    def res(p):
        rc = np.exp(p[1])
        return p[0] - np.log(rc + r) - 2 * np.log(rs + r) - y
    best = None
    for l0 in (-2.0, 1.0, 3.0, 5.0):
        s = least_squares(res, [y[n // 2] + 20, l0], bounds=([-80, np.log(1e-3)], [120, np.log(1e5)]))
        if best is None or s.cost < best.cost:
            best = s
    return np.log10(np.exp(best.x[1])), np.sqrt(np.mean(best.fun ** 2))


def fit_gamma(rho_fn, r1, r2, n=200):
    r = np.logspace(np.log10(r1), np.log10(r2), n)
    return -np.polyfit(np.log(r), np.log(rho_fn(r)), 1)[0]


# ------------------------------------------------------------ BCG dispersion
def bcg_sigma(bcg, Mext, Re, rg=np.logspace(-3, np.log10(3e4), 6000)):
    """Isotropic Jeans; luminosity-weighted sigma_los inside aperture R < Re
    (projected), and 3D sigma_1D weighted by light inside r < Re."""
    rho = bcg.rho(rg)
    Mt = bcg.M(rg) + Mext(rg)
    integ = rho * G * Mt / rg ** 2
    # nu(r) = int_r^inf integ dr  (cumulative from outside, trapezoid in r)
    seg = 0.5 * (integ[1:] + integ[:-1]) * np.diff(rg)
    nu = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
    w = np.where(rg <= Re, 1.0, 1.0 - np.sqrt(np.clip(1 - (Re / rg) ** 2, 0, 1)))
    lr = np.log(rg)
    num = np.trapezoid(4 * np.pi * rg ** 3 * nu * w, lr)
    den = np.trapezoid(4 * np.pi * rg ** 3 * rho * w, lr)
    m3 = rg <= Re
    num3 = np.trapezoid((4 * np.pi * rg ** 3 * nu)[m3], lr[m3])
    den3 = np.trapezoid((4 * np.pi * rg ** 3 * rho)[m3], lr[m3])
    return np.sqrt(num / den), np.sqrt(num3 / den3)
