# v1087_core.py -- independent verifier V, study 1087 (rotor cohesion vs law).
# Units: r in kpc, accelerations in (km/s)^2/kpc, kappa in kpc^2.
import numpy as np, glob, os
from scipy.linalg import solve_banded
from scipy.optimize import minimize_scalar

A0_SI = 1.132e-10
KPC = 3.0856775814913673e19
A0 = A0_SI * KPC / 1e6          # (km/s)^2/kpc  (~3493)
SPARC = 'data/sparc'

# ---------------- law ----------------
def h_of_s(s):
    """h = U1'(p) - p as a function of s = sqrt(1-p/a0) (works for complex s)."""
    p = A0 * (1 - s * s)
    f = 4 * (2 + s) / (3 * (1 + s) ** 2) - 0.5
    dU = 2 * p * f + p * p * 4 * (3 + s) / (3 * (1 + s) ** 3) / (2 * A0 * s)
    return dU - p

def h_and_dh(p):
    """odd extension h(-p) = -h(p); returns h(p), h'(p)."""
    ap = np.abs(p)
    s = np.sqrt(np.clip(1 - ap / A0, 1e-300, 1))
    hs = h_of_s(s + 1e-30j)
    dh_ds = hs.imag / 1e-30
    hval = hs.real
    dpds = -2 * A0 * s
    dh = dh_ds / dpds
    # small-p limit: h ~ p^2/a0 ; dh ~ 2p/a0 (avoid cancellation at tiny p)
    small = ap < 1e-6 * A0
    hval = np.where(small, ap * ap / A0, hval)
    dh = np.where(small, 2 * ap / A0, dh)
    return np.sign(p) * hval, dh

def law_p(g):
    """invert h(p) = g (vectorised bisection on s, then odd extension)."""
    g = np.asarray(g, float)
    ag = np.abs(g)
    lo = np.full(ag.shape, 1e-300); hi = np.ones(ag.shape)   # h decreasing in s
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        hm = h_of_s(mid)
        big = hm > ag
        lo = np.where(big, mid, lo); hi = np.where(big, hi, mid)
    s = 0.5 * (lo + hi)
    p = A0 * (1 - s * s)
    # tiny g: deep limit p = sqrt(a0 g) (bisection loses precision there)
    p = np.where(ag < 1e-10 * A0, np.sqrt(A0 * ag), p)
    return np.sign(g) * p

# ---------------- data ----------------
def read_table():
    gal = {}
    for l in open(os.path.join(SPARC, 'SPARC_Lelli2016c.mrt')).read().splitlines():
        t = l.split()
        if len(t) < 18: continue
        try:
            vals = [float(x) for x in t[1:18]]
        except ValueError:
            continue
        name = t[0]
        keys = ['T','D','e_D','f_D','Inc','e_Inc','L','e_L','Reff','SBeff','Rdisk','SBdisk','MHI','RHI','Vflat','e_Vflat','Q']
        gal[name] = dict(zip(keys, vals))
    return gal

def read_rotmod(name):
    rows = []
    for l in open(os.path.join(SPARC, 'rotmod', name + '_rotmod.dat')).read().splitlines():
        if l.startswith('#') or not l.strip(): continue
        rows.append([float(x) for x in l.split()[:6]])
    return np.array(rows)

def sample():
    tab = read_table()
    out = []
    for n, d in tab.items():
        if d['Q'] < 3 and d['Inc'] >= 30 and os.path.exists(os.path.join(SPARC, 'rotmod', n + '_rotmod.dat')):
            rc = read_rotmod(n)
            v3 = np.median(rc[-3:, 1])
            cls = 'dwarf' if v3 < 100 else ('LSB' if d['SBdisk'] < 100 else 'HSB')
            out.append(dict(name=n, rc=rc, cls=cls, Mb=0.5 * d['L'] + 1.33 * d['MHI'], **d))
    return out

# ---------------- galaxy model on a grid ----------------
class Galaxy:
    def __init__(self, g, N=3000, Rfac=4.0, alpha=5.0):
        self.g = g
        rc = g['rc']
        self.r, self.V, self.eV = rc[:, 0], rc[:, 1], rc[:, 2]
        comps = [rc[:, 3] * np.abs(rc[:, 3]) / rc[:, 0],
                 rc[:, 4] * np.abs(rc[:, 4]) / rc[:, 0],
                 rc[:, 5] * np.abs(rc[:, 5]) / rc[:, 0]]
        rl = self.r[-1]
        Rout = max(Rfac * rl, rl + 20.0)
        x = np.arange(1, N + 1) / N
        rg = Rout * np.expm1(alpha * x) / np.expm1(alpha)
        # merge data radii, drop grid nodes too close to them
        keep = np.ones(rg.size, bool)
        for rd in self.r:
            j = np.searchsorted(rg, rd)
            loc = (rg[min(j, rg.size - 1)] - rg[max(j - 1, 0)]) or rg[0]
            keep &= np.abs(rg - rd) > 0.3 * loc
        rg = np.unique(np.concatenate([rg[keep], self.r]))
        self.rg = np.concatenate([[0.0], rg])           # node 0: r=0, p=0
        self.idx = np.searchsorted(self.rg, self.r)
        assert np.allclose(self.rg[self.idx], self.r)
        # baryonic components on grid: linear in r between data, ~r inside, Kepler outside
        self.cg = []
        for c in comps:
            r1, rN = self.r[0], self.r[-1]
            y = np.interp(self.rg, self.r, c)
            y = np.where(self.rg < r1, c[0] * self.rg / r1, y)
            y = np.where(self.rg > rN, c[-1] * (rN / np.maximum(self.rg, 1e-30)) ** 2, y)
            self.cg.append(y)
        # FD operator L p = p'' + 2p'/r - 2p/r^2 at interior nodes 1..M-2
        r = self.rg
        hm = r[1:-1] - r[:-2]; hp = r[2:] - r[1:-1]; ri = r[1:-1]
        a_m = 2 / (hm * (hm + hp)); a_p = 2 / (hp * (hm + hp)); a_0 = -2 / (hm * hp)
        b_m = -hp / (hm * (hm + hp)); b_p = hm / (hp * (hm + hp)); b_0 = (hp - hm) / (hm * hp)
        self.Lm = a_m + 2 * b_m / ri
        self.Lp = a_p + 2 * b_p / ri
        self.L0 = a_0 + 2 * b_0 / ri - 2 / ri ** 2
        self.q = None

    def gb(self, Yd):
        return self.cg[0] + Yd * self.cg[1] + 1.4 * Yd * self.cg[2]

    def solve(self, kappa, Yd, tol=1e-12, maxit=200):
        """Returns p on grid. p(0)=0, p(Rout)=law(gb(Rout))."""
        gb = self.gb(Yd)
        pl = law_p(gb)
        if kappa == 0:
            return pl
        M = self.rg.size
        pb = pl[-1]
        # unknown q at interior nodes, p = a0 tanh(q)
        if self.q is None or self.q.size != M - 2:
            q = np.arctanh(np.clip(pl[1:-1] / A0, -1 + 1e-15, 1 - 1e-15))
        else:
            q = self.q.copy()
        g = gb[1:-1]
        scale = np.abs(g) + 1e-3 * A0
        def resid(q):
            p = A0 * np.tanh(q)
            pf = np.concatenate([[0.0], p, [pb]])
            Lp = self.Lm * pf[:-2] + self.L0 * pf[1:-1] + self.Lp * pf[2:]
            hv, dh = h_and_dh(p)
            return hv - kappa * Lp - g, p, dh
        F, p, dh = resid(q)
        for it in range(maxit):
            eq = np.exp(-2 * np.abs(q))
            dp = 4 * A0 * eq / (1 + eq) ** 2 + 1e-300
            ab = np.zeros((3, M - 2))
            ab[1] = (dh - kappa * self.L0) * dp
            ab[0, 1:] = -kappa * self.Lp[:-1] * dp[1:]
            ab[2, :-1] = -kappa * self.Lm[1:] * dp[:-1]
            dq = solve_banded((1, 1), ab, -F)
            n0 = np.max(np.abs(F) / scale)
            lam = 1.0
            while True:
                qn = np.clip(q + lam * dq, -20, 20)
                Fn, pn, dhn = resid(qn)
                n1 = np.max(np.abs(Fn) / scale)
                if not np.isfinite(n1): n1 = np.inf
                if n1 < n0 or lam < 1e-4:
                    break
                lam *= 0.5
            q, F, p, dh = qn, Fn, pn, dhn
            if not np.isfinite(n1):
                raise RuntimeError('solver failed')
            step = np.max(np.abs(lam * dq * dp)) / A0
            if (step < tol and n1 < 1e-8) or (n1 < 1e-11) or (it > 20 and n1 < 1e-7 and step < 1e-9):
                break
        self.q = q
        self.last_it = it
        self.last_res = n1
        return np.concatenate([[0.0], p, [pb]])

    def vmod2(self, kappa, Yd):
        p = self.solve(kappa, Yd)
        gtot = self.gb(Yd) + p
        return self.rg[self.idx] * gtot[self.idx], self.rg[self.idx] * self.gb(Yd)[self.idx]

    def chi2(self, kappa, Yd, prior=True):
        try:
            v2, _ = self.vmod2(kappa, Yd)
        except Exception:
            self.nfail = getattr(self, 'nfail', 0) + 1
            self.q = None
            return 1e30
        vm = np.sqrt(np.maximum(v2, 0))
        c = np.sum(((self.V - vm) / self.eV) ** 2)
        if prior:
            c += ((np.log10(Yd) - np.log10(0.5)) / 0.1) ** 2
        return c

    def fit(self, kappa):
        self.q = None
        res = minimize_scalar(lambda ly: self.chi2(kappa, 10 ** ly), bounds=(np.log10(0.5) - 0.7, np.log10(0.5) + 0.7),
                              method='bounded', options={'xatol': 1e-5})
        return res.fun, 10 ** res.x

# ---------------- Burkert ----------------
G = 4.30091e-6  # kpc (km/s)^2 / Msun
def burkert_v2(r, lrho, lr0):
    rho0, r0 = 10 ** lrho, 10 ** lr0
    x = r / r0
    m = np.pi * rho0 * r0 ** 3 * (np.log((1 + x) ** 2 * (1 + x * x)) - 2 * np.arctan(x))
    return G * m / r
