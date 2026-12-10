"""Dossier 1118 (V): core routines. Units: kpc, km/s, Msun."""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6                       # kpc (km/s)^2 / Msun
A0 = 1.132e-10 * 3.085677581e19 / 1e6  # (km/s)^2/kpc  (= 3493)
SPARC = '/home/claude/depot_gkr/data/sparc/'

# ------------------------------------------------------------------ data
def read_table1(path=SPARC + 'SPARC_Lelli2016c.mrt'):
    rows = {}
    with open(path) as f:
        lines = f.read().splitlines()
    # data lines: those after the last separator line
    sep = [i for i, l in enumerate(lines) if l.startswith('-----')]
    for l in lines[sep[-1] + 1:]:
        if len(l.strip()) == 0:
            continue
        f_ = l.split()
        name = f_[0]
        v = [float(x) for x in f_[1:18]]
        rows[name] = dict(T=int(v[0]), D=v[1], Inc=v[4], L=v[6], Reff=v[8], SBeff=v[9],
                          Rdisk=v[10], SBdisk=v[11], MHI=v[12], Vflat=v[14], Q=int(v[16]))
    return rows

def read_rotmod(name):
    d = np.loadtxt(SPARC + 'rotmod/%s_rotmod.dat' % name, comments='#')
    d = np.atleast_2d(d)
    return dict(r=d[:, 0], V=d[:, 1], e=d[:, 2], Vg=d[:, 3], Vd=d[:, 4], Vb=d[:, 5])

def load_sample(Qmax=2, incmin=30.0):
    t = read_table1()
    gal = []
    for name, p in t.items():
        if p['Q'] > Qmax or p['Inc'] < incmin:
            continue
        rc = read_rotmod(name)
        o = np.argsort(rc['r'])
        for k in rc: rc[k] = rc[k][o]
        g = dict(name=name, **p, **rc)
        # bulge luminosity (Upsilon=1 curves): L_bul = Vbul^2 r / G at last point (1e9 Lsun units -> Lsun)
        Lbul = max(rc['Vb'][-1] * abs(rc['Vb'][-1]) * rc['r'][-1] / G, 0.0)
        Ltot = p['L'] * 1e9
        g['Lbul'] = min(Lbul, Ltot)
        g['Ldisk'] = max(Ltot - g['Lbul'], 0.0)
        g['Mgas'] = 1.33 * p['MHI'] * 1e9
        g['hasbul'] = bool(np.any(rc['Vb'] > 0))
        gal.append(g)
    return gal

def Mbar(g, Yd, Yb):
    return Yd * g['Ldisk'] + Yb * g['Lbul'] + g['Mgas']

# ------------------------------------------------------------------ the law
def Vp(p):
    return 2 * p * ((1 - p / A0) ** -0.5 - 1)

def q_law(gb):
    """solve V'(q) = gb on [0, a0); vectorised by bisection in y=q/a0."""
    gb = np.asarray(gb, float)
    s = np.clip(gb, 0, None) / A0
    lo = np.zeros_like(s); hi = np.ones_like(s) * (1 - 1e-15)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        f = 2 * mid * ((1 - mid) ** -0.5 - 1) - s
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return 0.5 * (lo + hi) * A0

def V_law(r, Vbar2):
    gb = Vbar2 / r
    g = gb + q_law(gb)
    return np.sqrt(np.clip(g * r, 0, None))

# ------------------------------------------------------------------ baryon potential and ODE grid
def build_grid(r, hmax=0.02, rmin=1e-4, hin=0.03):
    """ln-r node grid containing all data radii; returns nodes x (and index of data nodes)."""
    xs = [np.log(rmin)]
    x1 = np.log(r[0])
    n = max(int(np.ceil((x1 - xs[0]) / hin)), 10)
    xs = list(np.linspace(np.log(rmin), x1, n + 1))
    idx = [len(xs) - 1]
    for i in range(1, len(r)):
        a, b = np.log(r[i - 1]), np.log(r[i])
        if b <= a + 1e-12:     # duplicate radius
            idx.append(len(xs) - 1); continue
        m = max(int(np.ceil((b - a) / hmax)), 1)
        xs += list(np.linspace(a, b, m + 1)[1:])
        idx.append(len(xs) - 1)
    return np.array(xs), np.array(idx)

def phi_component(rd, V2, rr):
    """Potential (Phi(0)=0) at radii rr for one component with signed V2 at data radii rd.
    Inside rd[0]: V2 ∝ r^2 ; between points V2 linear in r ; beyond last: Keplerian."""
    rr = np.asarray(rr, float)
    # potential at data nodes
    Pn = np.zeros(len(rd))
    Pn[0] = 0.5 * V2[0]
    for i in range(1, len(rd)):
        r1, r2 = rd[i - 1], rd[i]
        if r2 <= r1:
            Pn[i] = Pn[i - 1]; continue
        B = (V2[i] - V2[i - 1]) / (r2 - r1); A = V2[i - 1] - B * r1
        Pn[i] = Pn[i - 1] + A * np.log(r2 / r1) + B * (r2 - r1)
    out = np.empty_like(rr)
    inn = rr <= rd[0]
    out[inn] = 0.5 * V2[0] * (rr[inn] / rd[0]) ** 2
    k = np.searchsorted(rd, rr, side='left')
    for j in np.where(~inn)[0]:
        x = rr[j]; i = k[j]
        if i >= len(rd):
            out[j] = Pn[-1] + V2[-1] * rd[-1] * (1 / rd[-1] - 1 / x)
        else:
            r1, r2 = rd[i - 1], rd[i]
            if r2 <= r1:
                out[j] = Pn[i]; continue
            B = (V2[i] - V2[i - 1]) / (r2 - r1); A = V2[i - 1] - B * r1
            out[j] = Pn[i - 1] + A * np.log(x / r1) + B * (x - r1)
    return out

class IsoSolver:
    """Vectorised RK4 for spherical Poisson-Boltzmann with external baryon potential.
    Phi_b = Phi_gas + Yd*Phi_disk + Yb*Phi_bul, rho = rho0 exp(-(Phi_b+Phi_c)/sig2)."""
    def __init__(self, g, hmax=0.02):
        r = g['r']
        self.x, self.idx = build_grid(r, hmax=hmax)
        xm = 0.5 * (self.x[1:] + self.x[:-1])
        self.rn = np.exp(self.x); self.rm = np.exp(xm)
        s = lambda V: V * np.abs(V)
        self.P = {}
        for key, V in (('g', g['Vg']), ('d', g['Vd']), ('b', g['Vb'])):
            V2 = s(V)
            self.P[key] = (phi_component(r, V2, self.rn), phi_component(r, V2, self.rm))

    def Mc(self, rho0, sig2, Yd, Yb):
        rho0, sig2, Yd, Yb = np.broadcast_arrays(*[np.asarray(a, float) for a in (rho0, sig2, Yd, Yb)])
        Pg, Pd, Pb = self.P['g'], self.P['d'], self.P['b']
        r0 = self.rn[0]
        M = 4 * np.pi / 3 * rho0 * r0 ** 3
        Ph = 2 * np.pi / 3 * G * rho0 * r0 ** 2
        out = np.empty((len(self.idx),) + rho0.shape)
        di = 0
        inv = 1.0 / sig2
        fpr = 4 * np.pi * rho0
        def f(M, Ph, r, Pb_):
            return fpr * r ** 3 * np.exp(-(Pb_ + Ph) * inv), G * M / r
        for k in range(len(self.x) - 1):
            while di < len(self.idx) and self.idx[di] == k:
                out[di] = M; di += 1
            h = self.x[k + 1] - self.x[k]
            ra, rmid, rb = self.rn[k], self.rm[k], self.rn[k + 1]
            Pa = Pg[0][k] + Yd * Pd[0][k] + Yb * Pb[0][k]
            Pmid = Pg[1][k] + Yd * Pd[1][k] + Yb * Pb[1][k]
            Pbb = Pg[0][k + 1] + Yd * Pd[0][k + 1] + Yb * Pb[0][k + 1]
            k1m, k1p = f(M, Ph, ra, Pa)
            k2m, k2p = f(M + 0.5 * h * k1m, Ph + 0.5 * h * k1p, rmid, Pmid)
            k3m, k3p = f(M + 0.5 * h * k2m, Ph + 0.5 * h * k2p, rmid, Pmid)
            k4m, k4p = f(M + h * k3m, Ph + h * k3p, rb, Pbb)
            M = M + h / 6 * (k1m + 2 * k2m + 2 * k3m + k4m)
            Ph = Ph + h / 6 * (k1p + 2 * k2p + 2 * k3p + k4p)
        while di < len(self.idx):
            out[di] = M; di += 1
        return out   # shape (Ndata, *batch)

def nfw_V2(r, rhos, rs):
    x = r[:, None] / rs[None, :]
    return 4 * np.pi * G * rhos[None, :] * rs[None, :] ** 3 * (np.log1p(x) - x / (1 + x)) / r[:, None]

# ------------------------------------------------------------------ zoom optimiser
def zoom_min(fun, grids, nstart=3, K=5, maxit=60, sep=2, seeds=(), tol=1e-3):
    """fun: (n,d) -> (n,) objective. grids: list of 1D arrays (coarse grid per dim, fit coords).
    Takes the nstart best separated coarse minima (plus optional seeds) and refines each with
    an adaptive K^d pattern search: move when a better point is found, halve the box otherwise."""
    d = len(grids)
    mesh = np.stack(np.meshgrid(*grids, indexing='ij'), -1).reshape(-1, d)
    vals = fun(mesh)
    shape = [len(gg) for gg in grids]
    order = np.argsort(vals)
    steps = np.array([gg[1] - gg[0] if len(gg) > 1 else 0.0 for gg in grids])
    starts = []
    idxs = np.array(np.unravel_index(order, shape)).T
    for j, ij in zip(order, idxs):
        if not starts or all(np.max(np.abs(ij - s_[1])) > sep for s_ in starts):
            starts.append((j, ij))
        if len(starts) >= nstart: break
    inits = [(mesh[j].copy(), vals[j]) for j, _ in starts]
    for sd in seeds:
        sd = np.asarray(sd, float)
        inits.append((sd, fun(sd[None, :])[0]))
    best = (np.inf, None)
    offs1 = np.linspace(-1, 1, K)
    for c, fc in inits:
        w = steps.copy()
        for it in range(maxit):
            loc = np.stack(np.meshgrid(*[offs1 * w[i] for i in range(d)], indexing='ij'), -1).reshape(-1, d) + c
            v = fun(loc)
            m = np.argmin(v)
            if v[m] < fc - 1e-10:
                ws = np.where(w > 0, w, 1.0)
                on_edge = np.any(np.abs(np.abs((loc[m] - c) / ws) - 1) < 1e-9)
                c, fc = loc[m], v[m]
                if not on_edge:
                    w = w * 0.5
            else:
                w = w * 0.5
            if np.all(w <= steps * tol): break
        if fc < best[0]:
            best = (fc, c)
    return best[1], best[0], vals.min()

# ------------------------------------------------------------------ Amendment A1: partial support, collisionless charge
def Vp_safe(p):
    y = np.clip(p / A0, -1e300, 1 - 1e-12)
    return 2 * p * ((1 - y) ** -0.5 - 1)

class PSolver(IsoSolver):
    """rho = rho0 exp(-psi/sig2), dpsi/dr = g_eff = (1-eta) g_c + g_b - V'(g_c), g_c = G M_c/r^2.
    psi = (1-eta) Phi_c + Phi_b - W, dW/dr = V'(g_c). Returns M_c at data radii and a validity mask
    (False where g_c reached a0 somewhere inside the last data radius)."""
    def Mc(self, rho0, sig2, Yd, Yb, eta=0.0):
        rho0, sig2, Yd, Yb = np.broadcast_arrays(*[np.asarray(a, float) for a in (rho0, sig2, Yd, Yb)])
        Pg, Pd, Pb = self.P['g'], self.P['d'], self.P['b']
        r0 = self.rn[0]
        M = 4 * np.pi / 3 * rho0 * r0 ** 3
        Ph = 2 * np.pi / 3 * G * rho0 * r0 ** 2
        W = np.zeros_like(M)
        ok = np.ones(rho0.shape, bool)
        out = np.empty((len(self.idx),) + rho0.shape)
        di = 0
        inv = 1.0 / sig2; fpr = 4 * np.pi * rho0; e1 = 1.0 - eta
        def f(M, Ph, W, r, Pb_):
            gc = G * M / r ** 2
            return (fpr * r ** 3 * np.exp(-(Pb_ + e1 * Ph - W) * inv), G * M / r, r * Vp_safe(gc))
        for k in range(len(self.x) - 1):
            while di < len(self.idx) and self.idx[di] == k:
                out[di] = M; di += 1
            h = self.x[k + 1] - self.x[k]
            ra, rmid, rb = self.rn[k], self.rm[k], self.rn[k + 1]
            Pa = Pg[0][k] + Yd * Pd[0][k] + Yb * Pb[0][k]
            Pmid = Pg[1][k] + Yd * Pd[1][k] + Yb * Pb[1][k]
            Pbb = Pg[0][k + 1] + Yd * Pd[0][k + 1] + Yb * Pb[0][k + 1]
            a1 = f(M, Ph, W, ra, Pa)
            a2 = f(M + .5 * h * a1[0], Ph + .5 * h * a1[1], W + .5 * h * a1[2], rmid, Pmid)
            a3 = f(M + .5 * h * a2[0], Ph + .5 * h * a2[1], W + .5 * h * a2[2], rmid, Pmid)
            a4 = f(M + h * a3[0], Ph + h * a3[1], W + h * a3[2], rb, Pbb)
            M = M + h / 6 * (a1[0] + 2 * a2[0] + 2 * a3[0] + a4[0])
            Ph = Ph + h / 6 * (a1[1] + 2 * a2[1] + 2 * a3[1] + a4[1])
            W = W + h / 6 * (a1[2] + 2 * a2[2] + 2 * a3[2] + a4[2])
            bad = ~np.isfinite(M) | (G * M / rb ** 2 >= 0.999 * A0)
            ok &= ~bad
            M = np.where(bad, 0.0, M); Ph = np.where(bad, 0.0, Ph); W = np.where(bad, 0.0, W)
        while di < len(self.idx):
            out[di] = M; di += 1
        return out, ok
