"""Dossier 1126, verifier V: model for Coma UDGs under GKR v26 (law, polarisation, Jeans)."""
import csv
import numpy as np
from scipy.special import gammaincinv, gammainc, gamma as Gfun
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import cumulative_trapezoid

G = 4.30091e-6            # kpc (km/s)^2 / Msun
A0 = 3493.0               # (km/s)^2/kpc
SIG = 248.0               # km/s
KU = 6.1e12               # Msun (km/s)^2 / kpc
h = 0.7
RHO_CRIT = 277.536627 * h**2      # Msun/kpc^3
OM_C, OM_M = 0.26, 0.31
FC = OM_C / OM_M                  # charge fraction of cluster NFW
RHOBAR_C = OM_C * RHO_CRIT
PEN = 12.6

# ---------------------------------------------------------------- data
def load(path):
    rows = []
    with open(path) as f:
        lines = [l for l in f if not l.startswith('#')]
    for r in csv.DictReader(lines):
        d = dict(name=r['name'])
        for k in ['d_kpc', 'dmean_kpc', 'L_1e8', 'Re_kpc', 'n', 'ML', 'ML_err', 'sigma', 'sigma_err']:
            d[k] = float(r[k])
        d['central'] = int(r['central'])
        rows.append(d)
    return rows

# ---------------------------------------------------------------- law functions
def U1(p):
    p = np.asarray(p, float)
    s = np.sqrt(np.clip(1.0 - p / A0, 0, None))
    return np.where(p <= A0, p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5), np.inf)

def Vp(p):
    return 2 * p * ((1 - p / A0)**-0.5 - 1)

def Vp_inv(g):
    """Solve V'(q) = g, g >= 0 (vectorised, Newton on y = q/a0 with bracketing)."""
    g = np.atleast_1d(np.asarray(g, float))
    out = np.zeros_like(g)
    for i, gi in enumerate(g):
        if gi <= 0:
            out[i] = 0.0
            continue
        f = lambda q: Vp(q) - gi
        lo = 0.0
        hi = A0 * (1 - 1e-15)
        out[i] = brentq(f, lo, hi, xtol=1e-14 * A0, rtol=1e-13)
    return out

def Vp_inv_fast(g):
    """Tabulated inverse (log-interpolation) refined by 2 Newton steps."""
    g = np.asarray(g, float)
    q = np.exp(np.interp(np.log(np.maximum(g, 1e-300)), _LG, _LQ))
    for _ in range(2):
        x = q / A0
        Vpp = 2 * ((1 - x)**-0.5 - 1) + x * (1 - x)**-1.5
        q = np.clip(q - (Vp(q) - g) / Vpp, 1e-300, A0 * (1 - 1e-15))
    return q

_qtab = A0 * (1 - np.logspace(-14, 0, 4000)[::-1])  # dense near a0
_qtab = np.concatenate([A0 * np.logspace(-12, -0.0000001, 6000), _qtab])
_qtab = np.unique(_qtab[(_qtab > 0) & (_qtab < A0)])
_LG = np.log(Vp(_qtab)); _LQ = np.log(_qtab)
o = np.argsort(_LG); _LG, _LQ = _LG[o], _LQ[o]

# ---------------------------------------------------------------- Coma NFW
def mu(x):
    return np.log1p(x) - x / (1 + x)

class NFW:
    def __init__(self, M200, c=4.0):
        self.M200, self.c = M200, c
        self.R200 = (3 * M200 / (4 * np.pi * 200 * RHO_CRIT))**(1 / 3)
        self.rs = self.R200 / c
        self.rhos = M200 / (4 * np.pi * self.rs**3 * mu(c))
    def rho(self, r):
        x = r / self.rs
        return self.rhos / (x * (1 + x)**2)
    def M(self, r):
        return 4 * np.pi * self.rhos * self.rs**3 * mu(r / self.rs)
    def g(self, r):
        return G * self.M(r) / r**2
    def gamma(self, r):
        return 4 * np.pi * r**3 * self.rho(r) / self.M(r)

# ---------------------------------------------------------------- Sersic, Prugniel-Simien
class Sersic:
    def __init__(self, Mb, Re, n):
        self.Mb, self.Re, self.n = Mb, Re, n
        self.b = gammaincinv(2 * n, 0.5)
        self.p = 1.0 - 0.6097 / n + 0.05463 / n**2
        self.a = n * (3 - self.p)
        # rho = rho0 x^-p exp(-b x^(1/n)), x = r/Re
        self.rho0 = Mb / (4 * np.pi * self.Re**3 * n * self.b**(-self.a) * Gfun(self.a))
    def rho(self, r):
        x = r / self.Re
        return self.rho0 * x**(-self.p) * np.exp(-self.b * x**(1 / self.n))
    def M(self, r):
        x = r / self.Re
        return self.Mb * gammainc(self.a, self.b * x**(1 / self.n))
    def Sigma2D(self, R):
        x = R / self.Re
        return np.exp(-self.b * (x**(1 / self.n) - 1))   # unnormalised Sersic

# ---------------------------------------------------------------- member
class Member:
    """Baryons (Sersic) + law charge q_s: V'(q_s) = g_b (isolated law)."""
    def __init__(self, Mb, Re, n):
        self.s = Sersic(Mb, Re, n)
    def gb(self, r):
        return G * self.s.M(r) / r**2
    def q(self, r):
        return Vp_inv_fast(self.gb(r))
    def Mc(self, r):
        return r**2 * self.q(r) / G
    def Ms(self, r):
        return self.s.M(r) + self.Mc(r)
    def rho_c(self, r):
        """rho_s = div q / 4 pi G = (2 q/r + dq/dr) / 4 pi G, dq/dr = (dg_b/dr) / V''(q)."""
        gb = self.gb(r)
        q = self.q(r)
        dgb = 4 * np.pi * G * self.s.rho(r) - 2 * gb / r
        x = q / A0
        Vpp = 2 * ((1 - x)**-0.5 - 1) + x * (1 - x)**-1.5
        return (2 * q / r + dgb / Vpp) / (4 * np.pi * G)

def jacobi(mem, nfw, R):
    k = nfw.M(R) / R**3 * (3 - nfw.gamma(R))
    f = lambda rj: mem.Ms(rj) / rj**3 - k
    lo, hi = 1e-3 * mem.s.Re, 1e5
    if f(lo) < 0:
        return 0.0
    return brentq(f, lo, hi, rtol=1e-10)

# ---------------------------------------------------------------- polarisation eigenproblem
def lowest_eig(mem, rJ, rho_ext, N=3000, rmin=None, use_A=False, want_value=True):
    """Lowest eigenvalue Lambda of E2 relative to the norm int 4 pi r^2 (pi^2/4) u^2 dr:
    E2 = int 4 pi r^2 [(K/2) u'^2 + (pi^2/4) D u^2] dr ; u(rJ) = 0, Neumann at rmin.
    Lambda < 0  <=> the non-polarisable phase is unstable (member polarisable).
    Lambda has units of energy density (Msun (km/s)^2/kpc^3); also returns Sylvester count."""
    if rmin is None:
        rmin = 1e-4 * mem.s.Re
    x = np.linspace(np.log(rmin), np.log(rJ), N)
    dx = x[1] - x[0]
    r = np.exp(x)
    q = mem.q(r)
    D = U1(q) / (4 * np.pi * G) - (mem.rho_c(r) + rho_ext) * SIG**2 + PEN * RHOBAR_C * SIG**2
    if use_A:
        D = D + q**2 / (8 * np.pi * G)
    rh = np.exp(0.5 * (x[1:] + x[:-1]))
    k = KU / 2 * rh / dx
    n = N - 1                     # node N-1 fixed at zero
    diag = np.zeros(n); off = -k[:n - 1].copy()
    diag += k[:n]
    diag[1:] += k[:n - 1]
    w = (np.pi**2 / 4) * r[:n]**3 * dx       # mass matrix (diagonal), trapezoid-ish
    w[0] *= 0.5
    diag_full = diag + D[:n] * w
    def nneg(shift):
        # Sturm/Sylvester count of negative pivots of (A - shift*B), LDL^T
        dg = diag_full - shift * w
        dpiv = dg[0]; cnt = int(dpiv < 0)
        for i in range(1, n):
            dpiv = dg[i] - off[i - 1]**2 / dpiv
            cnt += dpiv < 0
        return cnt
    if not want_value:
        return (-1.0 if nneg(0.0) > 0 else 1.0), D, r
    # bisection for lowest eigenvalue in t = asinh(lambda/S): nneg(shift) >= 1 iff lambda_min < shift
    S = 1e5
    tlo, thi = np.arcsinh(-1e17 / S), np.arcsinh(1e17 / S)
    for _ in range(80):
        tm = 0.5 * (tlo + thi)
        if nneg(S * np.sinh(tm)) >= 1: thi = tm
        else: tlo = tm
    return S * np.sinh(0.5 * (tlo + thi)), D, r

def state(mem, nfw, R, **kw):
    rJ = jacobi(mem, nfw, R)
    rho_ext = FC * nfw.rho(R)
    lam, D, r = lowest_eig(mem, rJ, rho_ext, **kw)
    return dict(rJ=rJ, lam=lam, pol=lam < 0, rho_ext=rho_ext, Dmin=D.min(),
                gext=nfw.g(R), gamma=nfw.gamma(R))

# ---------------------------------------------------------------- Jeans
def make_grid(Re, N=1500):
    return np.logspace(np.log10(1e-4 * Re), np.log10(200 * Re), N)

def gfield(mem, r, model, rJ=None, gext=0.0, efe='avg'):
    """Total radial (inward) field at r for each kinematic model."""
    gb = mem.gb(r)
    if model == 'pol':               # isolated law, untruncated
        return gb + mem.q(r)
    if model == 'pol_trunc':         # law inside rJ, charge mass frozen beyond
        Mc = mem.Mc(np.minimum(r, rJ))
        return gb + G * Mc / r**2
    if model == 'a':                 # frozen charge truncated at rJ
        Mc = mem.Mc(np.minimum(r, rJ))
        return gb + G * Mc / r**2
    if model == 'b':                 # collapsed: Mc(r) -> Mc_trunc(2r)
        Mc = mem.Mc(np.minimum(2 * r, rJ))
        return gb + G * Mc / r**2
    if model == 'newt':
        return gb
    if model == 'efe':
        q0 = Vp_inv_fast(np.array([gext]))[0]
        if efe == 'par':             # g_b parallel to g_ext
            return gb + Vp_inv_fast(gb + gext) - q0
        # angle average over mu = cos(angle between r_hat and g_ext)
        mus, wts = np.polynomial.legendre.leggauss(64)
        out = np.zeros_like(r)
        for m, wt in zip(mus, wts):
            wx = gb + gext * m          # component along r_hat (inward) of g_b + g_ext
            wperp = gext * np.sqrt(1 - m**2)
            wn = np.sqrt(wx**2 + wperp**2)
            Q = Vp_inv_fast(wn)
            out += 0.5 * wt * Q * wx / wn   # radial component of q_tot; <q0 mu> = 0
        return gb + out
    raise ValueError(model)

def sigma_ap(mem, model, beta, Rap, rJ=None, gext=0.0, efe='avg', N=1500, check=False):
    Re = mem.s.Re
    r = make_grid(Re, N)
    rho = mem.s.rho(r)
    g = gfield(mem, r, model, rJ, gext, efe)
    # rho sigma_r^2 (r) = r^-2beta int_r^inf r'^2beta rho g dr'
    integrand = r**(2 * beta) * rho * g * r          # d r = r d ln r
    lnr = np.log(r)
    cum = cumulative_trapezoid(integrand, lnr, initial=0)
    P = (cum[-1] - cum) * r**(-2 * beta)
    if check:
        # virial check: int 4pi r^2 rho (sr^2 + 2 st^2) dr = int 4 pi r^2 rho g r dr
        lhs = np.trapezoid(4 * np.pi * r**3 * P * (3 - 2 * beta), lnr)
        rhs = np.trapezoid(4 * np.pi * r**3 * rho * g * r, lnr)
    lnP = np.log(np.maximum(P, 1e-300))
    # projection: Sigma sigma_los^2(R) = 2 int_0^inf (1 - beta R^2/r^2) P dz ; Sigma(R) = 2 int rho dz
    Rg = Rap * np.concatenate([[1e-4], np.linspace(0.0, 1.0, 201)[1:]])
    Rg = np.unique(np.concatenate([Rap * np.logspace(-4, 0, 120), Rg]))
    z = np.concatenate([[0.0], np.logspace(np.log10(1e-5 * Re), np.log10(200 * Re), 1200)])
    num = np.zeros_like(Rg); den = np.zeros_like(Rg)
    for i, R in enumerate(Rg):
        rr = np.sqrt(R**2 + z**2)
        rr = np.clip(rr, r[0], r[-1])
        Pz = np.exp(np.interp(np.log(rr), lnr, lnP))
        rz = mem.s.rho(rr)
        num[i] = 2 * np.trapezoid((1 - beta * R**2 / rr**2) * Pz, z)
        den[i] = 2 * np.trapezoid(rz, z)
    s2 = np.trapezoid(num * 2 * np.pi * Rg, Rg) / np.trapezoid(den * 2 * np.pi * Rg, Rg)
    if check:
        return np.sqrt(s2), lhs / rhs
    return np.sqrt(s2)
