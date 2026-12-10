"""Dossier 1110 (amendment A1) - verifier V. Thermalised (condensed, at rest) charge in a polarised dwarf.
Joint equilibrium of the charge M_c(r) and the state field u(r) at given charge mass, expulsion allowed.

Energy (spherical, baryons fixed, per 4piG where stated):
  E = int [K/2 u'^2 + (lam U1(q) - (1-lam+lam^2) q^2/2)/4piG - rho sig*^2 lam + Pi(lam)] dV + int rho Phi_b dV
  (the lam-dependent part is exactly core.Obj's functional; -q^2/8piG is the charge's Newtonian self-energy)
Force per unit mass on the charge (variation of E w.r.t. rho, outward positive):
  F = -g_b + lam V'(q) - (1-lam)^2 q + sig*^2 dlam/dr          (lam=1: -g_b + V'(q); lam=0: Newtonian)
Cold equilibrium at rest: F = 0 wherever rho > 0 -> local algebraic equation for q_eq(r) given lam(r):
  h(q) = lam V'(q) - (1-lam)^2 q = g_b - sig*^2 lam'   ->  M_eq(r) = r^2 q_eq / G.
Charge fills from the centre the radii where M_eq is increasing (cummax construction); what cannot be held
(M_c > max M_eq where lam>0) is expelled. u is then re-minimised (relaxed penalty) at the new charge. Iterate.
"""
from common import *
from sim import plummer_M, plummer_a

def q_eq(lam, S):
    """largest root of lam V'(q) - (1-lam)^2 q = S on [0, a0); nan where lam ~ 0 (no static support). Vectorised."""
    lam = np.asarray(lam, float); S = np.asarray(S, float)
    qs = np.linspace(0, 0.999 * A0, 800)
    H = lam[:, None] * Vp(qs)[None, :] - ((1 - lam)**2)[:, None] * qs[None, :] - S[:, None]
    neg = H < 0
    last = np.where(neg.any(1), neg.shape[1] - 1 - np.argmax(neg[:, ::-1], 1), -1)
    lo = qs[np.clip(last, 0, len(qs) - 1)]; hi = qs[np.clip(last + 1, 0, len(qs) - 1)]
    f = lambda q: lam * Vp(q) - (1 - lam)**2 * q - S
    for _ in range(50):
        mid = 0.5 * (lo + hi); fm = f(mid)
        lo = np.where(fm < 0, mid, lo); hi = np.where(fm < 0, hi, mid)
    out = 0.5 * (lo + hi)
    out[last == -1] = 0.0                       # S <= 0: no charge needed
    out[last == len(qs) - 1] = 0.999 * A0       # saturated (area law)
    out[lam < 1e-6] = np.nan
    return out

class Thermal:
    def __init__(self, Mb, ab, Mc, z, M200=None, n=260, rmin=1e-3, verbose=False, box=1.0, edge_mode=False):
        self.Mb, self.ab, self.Mc0, self.z = Mb, ab, Mc, z
        core.DPEN = Dpen(z)
        self.thr = thr_coex(z) * rhobar(z)
        M200 = Mc if M200 is None else M200
        p, r200, c = nfw_at(M200, z)
        self.p_init = p
        R = edge(p, z) * box
        self.edge_mode = edge_mode
        self.n, self.rmin = n, rmin
        self.r = np.concatenate([[0.0], np.geomspace(rmin, R, n)])
        Mr = np.minimum(p.M(self.r), Mc)
        self.Mr = Mr
        self.R = R
        self.u = None
        self.verbose = verbose

    def obj(self):
        r, M = self.r, self.Mr
        rho = np.zeros_like(r)
        dM = np.diff(M); dV = 4 * np.pi / 3 * np.diff(r**3)
        rc = np.diff(M) / dV
        rho[1:] = rc; rho[0] = rc[0]
        rho = np.maximum(rho, 0)
        q = np.zeros_like(r); q[1:] = G * M[1:] / r[1:]**2
        core.DPEN = Dpen(self.z)
        return Obj(r, rho, q, "", True), rho, q

    def solve_u(self):
        o, rho, q = self.obj()
        if self.u is None or len(self.u) != len(self.r) - 1:
            f, u = o.minimise(K_U)
        else:
            f, u = o.minimise(K_U, np.maximum(self.u, 1e-3))
            f1, u1 = o.minimise(K_U)
            if f1 < f: f, u = f1, u
        self.u, self.F = u, f
        self.Ksp = o.K_spont()
        return u

    def step(self, w=0.3):
        u = np.append(self.solve_u(), 0.0)
        lam = np.sin(np.pi * u / 2)**2
        r = self.r
        dlam = np.gradient(lam, r)
        gb = np.zeros_like(r); gb[1:] = G * plummer_M(r[1:], self.Mb, self.ab) / r[1:]**2
        S = gb - SIGS**2 * dlam
        qe = q_eq(lam, S)
        Meq = np.where(np.isfinite(qe), r**2 * np.nan_to_num(qe) / G, 0.0)
        Meq[0] = 0
        # stop at first radius where no static support exists (lam ~ 0)
        bad = ~np.isfinite(qe); bad[0] = False
        if bad.any():
            kb = np.argmax(bad); Meq[kb:] = Meq[kb - 1] if kb > 0 else 0
        Mnew = np.minimum(np.maximum.accumulate(Meq), self.Mc0)
        self.held = Mnew[-1]
        self.Mr = (1 - w) * self.Mr + w * Mnew
        self.lam, self.Meq, self.dlam = lam, Meq, dlam
        if self.edge_mode:
            rho = np.diff(self.Mr) / (4 * np.pi / 3 * np.diff(r**3))
            k = np.where(rho >= self.thr)[0]
            if len(k):
                Rn = r[k.max() + 1]
                if Rn < 0.98 * r[-1]:
                    rn = np.concatenate([[0.0], np.geomspace(self.rmin, Rn, self.n)])
                    self.Mr = np.interp(rn, r, self.Mr); uu = np.interp(rn[:-1] / Rn, r[:-1] / r[-1], self.u)
                    self.r = rn; self.u = uu
        return np.max(np.abs(Mnew - self.Mr)) / self.Mc0

    def run(self, nit=60, tol=1e-3):
        for it in range(nit):
            d = self.step()
            if self.verbose:
                print(f"   it {it:2d} dM={d:.2e} held={self.held:.3e} umax={np.max(self.u):.2f} lam(1kpc)={np.interp(1.0, self.r, self.lam):.2f} "
                      f"Ksp/Ku={self.Ksp/K_U:.2f} F={self.F:.3e}", flush=True)
            if d < tol: break
            if np.max(self.u) < 1e-2: break
        return self

    def diag(self):
        r, M = self.r, self.Mr
        Mc = lambda x: np.interp(x, r, M)
        rho150 = (Mc(0.225) - Mc(0.1)) / (4 * np.pi / 3 * (0.225**3 - 0.1**3))
        rg = np.geomspace(0.05, r[-1], 400)
        Vc = np.sqrt(G * (Mc(rg) + plummer_M(rg, self.Mb, self.ab)) / rg)
        # half-mass radius of the held charge and location of the bulk
        rh = np.interp(0.5 * M[-1], M, r)
        lam1 = np.interp(1.0, r, self.lam)
        return dict(rho150=rho150, M300=Mc(0.3), M1=Mc(1.0), Vmax=Vc.max(), rmax=rg[np.argmax(Vc)], held=M[-1],
                    rh=rh, R=r[-1], umax=np.max(self.u), lam1=lam1)

def total_energy(o, u, Mr, r, Mb, ab):
    """full energy: core functional (lam-dependent part) + Newtonian self-energy of the charge + baryon cross term."""
    f, _ = o.energy(u, K_U)
    self_N = -np.sum(o.c * o.q**2 / (2 * 4 * np.pi * G))
    dM = np.diff(Mr); rm = 0.5 * (r[1:] + r[:-1])
    cross = np.sum(dM * (-G * Mb / np.sqrt(rm**2 + ab**2)))
    return f + self_N + cross

def equilibrium(Mb, ab, M200, z, box=1.0, edge_mode=False, Mc=None):
    """thermalised equilibrium starting from the LCDM NFW charge inside the coexistence edge.
    Returns dict of diagnostics, incl. NFW reference and energy released per unit charge mass."""
    p, r200, c = nfw_at(M200, z)
    R = edge(p, z)
    Mc = p.M(R) if Mc is None else Mc
    core.DPEN = Dpen(z)
    T = Thermal(Mb, ab, Mc, z, M200=M200, box=box, edge_mode=edge_mode)
    o0, _, _ = T.obj()
    Ks0 = o0.K_spont()
    out = dict(z=z, M200=M200, Mc=Mc, R=R, Ksp0=Ks0 / K_U, nfw_rho150=p.rho(0.15), nfw_M300=p.M(0.3), nfw_Vmax=vmax(p))
    if Ks0 <= K_U:
        out.update(pol=False); return out, T
    f0, u0 = o0.minimise(K_U)
    E0 = total_energy(o0, u0, T.Mr, T.r, Mb, ab)
    T.run()
    o1, _, _ = T.obj()
    E1 = total_energy(o1, T.u, T.Mr, T.r, Mb, ab)
    d = T.diag()
    out.update(pol=np.max(T.u) > 1e-2, Ksp1=T.Ksp / K_U, dE_per_M=(E0 - E1) / T.Mr[-1], **d)
    return out, T
