"""Dossier 1114 - verifier V. Shared tools: inventory (1104/V halo.py), state-field energy (1102/V core.py),
cold static charge in a given lam(r) (1110/V construction, re-written with the article a0 = 3493)."""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1102/V"); sys.path.insert(0, "/home/claude/gkr/dossier_1104/V")
import numpy as np
from scipy.optimize import brentq
import core
from core import G, SIGS, Obj, FOURPIG, law_q, RHOBAR
from halo import Halo

A0 = core.A0                      # 3493 (km/s)^2/kpc, article value
KU = 6.1e12                       # Msun (km/s)^2 / kpc  (v26)
K1 = np.pi * SIGS**2 / (2 * G)    # V_inf = sqrt(K/K1)
def vinf(K): return np.sqrt(K / K1)

def Vp(p):
    p = np.clip(p, 0, 0.999 * A0)
    return 2 * p * (1 / np.sqrt(1 - p / A0) - 1)

def Mb_of_V(V):                   # deep-law BTFR V^4 = G Mb a0
    return V**4 / (G * A0)

def q_eq(lam, S):
    """largest root q of lam V'(q) - (1-lam)^2 q = S, q<a0; nan where lam~0 (no static support)."""
    lam = np.asarray(lam, float); S = np.asarray(S, float)
    qs = np.linspace(0, 0.999 * A0, 1500)
    H = lam[:, None] * Vp(qs)[None, :] - ((1 - lam)**2)[:, None] * qs[None, :] - S[:, None]
    neg = H < 0
    last = np.where(neg.any(1), neg.shape[1] - 1 - np.argmax(neg[:, ::-1], 1), -1)
    lo = qs[np.clip(last, 0, len(qs) - 1)]; hi = qs[np.clip(last + 1, 0, len(qs) - 1)]
    f = lambda q: lam * Vp(q) - (1 - lam)**2 * q - S
    for _ in range(50):
        mid = 0.5 * (lo + hi); fm = f(mid)
        lo = np.where(fm < 0, mid, lo); hi = np.where(fm < 0, hi, mid)
    out = 0.5 * (lo + hi)
    out[last == -1] = 0.0
    out[last == len(qs) - 1] = 0.999 * A0
    out[lam < 1e-4] = np.nan
    return out

class Joint:
    """Joint cold equilibrium of charge M(r) and u(r).  bc: 'fixed' (u=0 at R given),
    'edge' (u=0 at the current outer edge of the charge, re-gridded each step)."""
    def __init__(self, Mb, a_b, Mdom, rex, R, K=KU, n=320, rmin=0.05, bc="fixed", relaxed=True):
        self.Mb, self.ab, self.Mdom, self.K, self.n, self.rmin, self.bc, self.relaxed = Mb, a_b, Mdom, K, n, rmin, bc, relaxed
        self.setgrid(R)
        # initial state: the law up to rex, all the inventory (sharp edge)
        gb = self.gb(self.r)
        Ml = np.zeros_like(self.r); Ml[1:] = self.r[1:]**2 * law_q(gb[1:]) / G
        self.Mr = np.minimum(np.maximum.accumulate(Ml), Mdom)
        self.u = None
    def setgrid(self, R):
        self.R = R
        self.r = np.concatenate([[0.0], np.geomspace(self.rmin, R, self.n)])
    def Mbar(self, r): return self.Mb * r**2 / (r + self.ab)**2
    def gb(self, r):
        out = np.zeros_like(r); out[r > 0] = G * self.Mbar(r[r > 0]) / r[r > 0]**2; return out
    def obj(self):
        r, M = self.r, self.Mr
        rho = np.zeros_like(r); rc = np.diff(M) / (4 * np.pi / 3 * np.diff(r**3))
        rho[1:] = rc; rho[0] = rc[0]; rho = np.maximum(rho, 0)
        q = np.zeros_like(r); q[1:] = G * M[1:] / r[1:]**2
        return Obj(r, rho, q, "", self.relaxed)
    def solve_u(self):
        o = self.obj()
        f1, u1 = o.minimise(self.K)
        if self.u is not None and len(self.u) == len(self.r) - 1:
            f2, u2 = o.minimise(self.K, np.maximum(self.u, 1e-3))
            if f2 < f1: f1, u1 = f2, u2
        self.u, self.F = u1, f1
        return u1
    def step(self, w=0.3):
        u = np.append(self.solve_u(), 0.0)
        lam = np.sin(np.pi * u / 2)**2
        r = self.r
        dlam = np.gradient(lam, r)
        S = self.gb(r) - SIGS**2 * dlam
        qe = q_eq(lam, S)
        Meq = np.where(np.isfinite(qe), r**2 * np.nan_to_num(qe) / G, 0.0); Meq[0] = 0
        bad = ~np.isfinite(qe); bad[0] = False
        if bad.any():
            kb = np.argmax(bad); Meq[kb:] = Meq[kb - 1] if kb > 0 else 0
        Mnew = np.minimum(np.maximum.accumulate(Meq), self.Mdom)
        self.held = Mnew[-1]
        d = np.max(np.abs(Mnew - self.Mr)) / self.Mdom
        self.Mr = (1 - w) * self.Mr + w * Mnew
        self.lam, self.dlam, self.qe = lam, dlam, qe
        if self.bc == "edge":
            k = np.where(self.Mr >= 0.999 * self.Mr[-1])[0][0]
            Rn = max(r[k] * 1.02, 2 * self.rmin)
            if Rn < 0.97 * self.R:
                rold, Mold, uold = r, self.Mr, np.append(self.u, 0.0)
                self.setgrid(Rn)
                self.Mr = np.interp(self.r, rold, Mold)
                self.u = np.interp(self.r, rold, uold)[:-1]
        return d
    def run(self, nit=80, tol=2e-3, verbose=False):
        for it in range(nit):
            d = self.step()
            if verbose:
                print(f"  it {it} d={d:.2e} R={self.R:.1f} held={self.held:.3e} umax={self.u.max():.2f}", flush=True)
            if d < tol and self.bc == "fixed": break
            if self.u.max() < 1e-2: break
        return self
    def diag(self):
        r, M = self.r, self.Mr
        Mtot = M[-1]
        r_edge = r[np.where(M >= 0.999 * Mtot)[0][0]]
        rg = np.geomspace(1.0, r[-1], 500)
        Mc = np.interp(rg, r, M)
        Vc = np.sqrt(G * (Mc + self.Mbar(rg)) / rg)
        Ml = rg**2 * law_q(self.gb(rg)) / G
        Vl = np.sqrt(G * (Ml + self.Mbar(rg)) / rg)
        ratio = Vc / Vl
        lam = np.interp(rg, r, self.lam)
        i9 = np.where(lam < 0.9)[0]
        r09 = rg[i9[0]] if len(i9) else np.nan
        return dict(r_edge=r_edge, held=Mtot / self.Mdom, bump=ratio.max(), r_bump=rg[np.argmax(ratio)],
                    r09=r09, rg=rg, ratio=ratio, lam=lam, qmax=np.nanmax(G * M[1:] / r[1:]**2) / A0)
