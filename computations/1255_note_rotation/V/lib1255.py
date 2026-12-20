"""Dossier 1255 - verifier V. Independent re-implementation of the author's note
'Rotation interne et thermodynamique des domaines galactiques' (reduced model of sections 5-8, 13-18).

Reduced units (note, section 8): x = r/L, L = sqrt(K_u/Pi0); energy unit E_u = 4 pi Pi0 L^3;
b = rho/rho0 with rho0 = Pi0/sig*^2 ; w = q/a0 ; m = x^2 w (cumulative carrier mass, Gauss: (x^2 w)' = x^2 b / A).
Energy (radial integrals int x^2 dx):
  e = int [ u'^2/2 + Pi(lam) + b (phi - lam) + B F(lam,w) + (B kb/2) lam (X'^2 + 2 X^2/x^2) ] + zeta I_h^2 / I_f
  Pi = lam/(1+lam), F = lam v(w) - (1-lam)^2 w^2/2, X = lam w, I_h = int h b x^2, I_f = int f x^2.
Discretisation: nodes x_0=0 < ... < x_N (box), u_N = 0; cumulative mass M_i at nodes (cell masses dM_j >= 0);
gradient terms on cells, local terms lumped on nodes (dual volumes), carrier terms on cells with node averages.
"""
import numpy as np

# ---------------- constants (SI) ----------------
G = 6.67430e-11
C_LIGHT = 299792458.0
MSUN = 1.98847e30
KPC = 3.0856775814913673e19
MYR = 3.15576e13
A0 = 1.132e-10
SIGS = 248e3
PI0 = 3.45e-15
KU27 = 4e29
KAPPA_KPC2 = 0.1
MB = 6e10 * MSUN
RB_KPC = 5.0
KB = 1.380649e-23
EV = 1.602176634e-19
HBAR = 1.054571817e-34


class Units:
    def __init__(self, k=1.0):
        self.k = k
        self.Ku = k * KU27
        self.L = np.sqrt(self.Ku / PI0)            # m
        self.Lkpc = self.L / KPC
        self.Eu = 4 * np.pi * PI0 * self.L**3
        self.A = A0 * SIGS**2 / (4 * np.pi * G * PI0 * self.L)
        self.B = A0**2 / (4 * np.pi * G * PI0)
        self.kb = KAPPA_KPC2 / self.Lkpc**2
        self.rho0 = PI0 / SIGS**2
        self.ell = np.sqrt(2) * self.L / np.pi
        self.tc = self.ell / C_LIGHT
        self.xb = RB_KPC / self.Lkpc
        self.phis = G * MB / (SIGS**2 * self.L)     # phi = -phis/sqrt(x^2+xb^2)
        self.ybs = G * MB / (A0 * self.L**2)        # y_b = ybs x/(x^2+xb^2)^1.5

    def phi(self, x):
        return -self.phis / np.sqrt(x**2 + self.xb**2)

    def yb(self, x):
        return self.ybs * x / (x**2 + self.xb**2)**1.5

    def mred(self, Msun):
        return G * Msun * MSUN / (A0 * self.L**2)

    def msun(self, m):
        return m * A0 * self.L**2 / (G * MSUN)


# ---------------- rotor potential (cold branch, v27) ----------------
def v(w):
    z = np.sqrt(1 - w)
    return (1 - z)**3 * (5.0 / 3.0 + z)


def vp(w):
    z = np.sqrt(1 - w)
    return 2 * w * (1 / z - 1)


def vpp(w):
    z = np.sqrt(1 - w)
    return 1 / z + 1 / z**3 - 2


def w_law(y):
    """solve v'(w) = y (algebraic law, no cohesion)"""
    y = np.atleast_1d(np.asarray(y, float))
    w = np.minimum(np.sqrt(np.maximum(y, 0)), 0.9)
    for _ in range(80):
        w = np.clip(w - (vp(w) - y) / np.maximum(vpp(w), 1e-300), 1e-300, 0.999999)
    return w


# ---------------- transfer cases ----------------
CASES = {
    'A': dict(h=lambda l: l, hl=lambda l: np.ones_like(l), hll=lambda l: np.zeros_like(l), a=0.5, zeta=0.10),
    'B': dict(h=lambda l: l**2, hl=lambda l: 2 * l, hll=lambda l: 2 + 0 * l, a=1 / 8, zeta=0.03),
    'C': dict(h=lambda l: l**2 * (3 - 2 * l), hl=lambda l: 6 * l - 6 * l**2, hll=lambda l: 6 - 12 * l, a=1 / 8, zeta=0.10),
    'D': dict(h=lambda l: l * (1 - (1 - l)**3), hl=lambda l: 1 - (1 - l)**3 + 3 * l * (1 - l)**2,
              hll=lambda l: 6 * (1 - l)**2 - 6 * l * (1 - l), a=1 / 16, zeta=0.16),
}


def lam_of_u(u):
    s = np.sin(np.pi * u / 2)
    return s * s, (np.pi / 2) * np.sin(np.pi * u), (np.pi**2 / 2) * np.cos(np.pi * u)


class Model:
    """discrete reduced energy for one case"""

    def __init__(self, case='D', k=1.0, x=None, zeta=None, kappa_on=True, a=None):
        self.case = case
        self.U = Units(k)
        c = CASES[case]
        self.h, self.hl, self.hll = c['h'], c['hl'], c['hll']
        self.a = c['a'] if a is None else a
        self.zeta = c['zeta'] if zeta is None else zeta
        self.kb = self.U.kb if kappa_on else 0.0
        if x is not None:
            self.set_grid(x)

    def f(self, l):
        return self.a * l + (1 - self.a) * l**2

    def fl(self, l):
        return self.a + 2 * (1 - self.a) * l

    def fll(self, l):
        return 2 * (1 - self.a) + 0 * l

    def set_grid(self, x):
        self.x = x
        self.N = len(x) - 1
        dx = np.diff(x)
        xm = 0.5 * (x[1:] + x[:-1])
        self.dx = dx
        self.xm = xm
        self.Wg = xm**2 / dx
        xh = np.concatenate([[0.0], xm, [x[-1]]])
        self.Vn = (xh[1:]**3 - xh[:-1]**3) / 3.0
        self.Vc = (x[1:]**3 - x[:-1]**3) / 3.0
        self.phic = self.U.phi(xm)
        self.x2 = np.where(x > 0, x**2, 1.0)
        self.xi2 = np.where(x > 0, 1 / self.x2, 0.0)

    def fields(self, u, M):
        lam, lu, luu = lam_of_u(u)
        w = M * self.xi2
        return lam, lu, luu, w

    def energy(self, u, M, parts=False):
        U = self.U
        B, A, kb = U.B, U.A, self.kb
        lam, lu, luu, w = self.fields(u, M)
        X = lam * w
        dM = np.diff(M)
        lc = 0.5 * (lam[1:] + lam[:-1])
        hc = 0.5 * (self.h(lam[1:]) + self.h(lam[:-1]))
        Eg = 0.5 * np.sum(self.Wg * np.diff(u)**2)
        EPi = np.sum(self.Vn * lam / (1 + lam))
        F = lam * v(w) - (1 - lam)**2 * w**2 / 2
        EF = B * np.sum(self.Vn * F)
        Ek = 0.5 * B * kb * (np.sum(self.Wg * lc * np.diff(X)**2) + 2 * np.sum(self.Vn * lam * X**2 * self.xi2))
        Eb = A * np.sum(dM * (self.phic - lc))
        Ih = A * np.sum(dM * hc)
        If = np.sum(self.Vn * self.f(lam))
        Er = self.zeta * Ih**2 / If
        Ex = np.sum(self.Vn * lam * self.gext) if getattr(self, 'gext', None) is not None else 0.0
        E = Eg + EPi + EF + Ek + Eb + Er + Ex
        if parts:
            return dict(E=E, Eg=Eg, EPi=EPi, EF=EF, Ek=Ek, Eb=Eb, Er=Er, Ih=Ih, If=If,
                        bf=Ih / If, p=self.zeta * (Ih / If)**2, d=2 * self.zeta * Ih / If)
        return E

    def grad(self, u, M, frozen=None):
        """gradient wrt u and M (all nodes). frozen=(d,p): E_rot replaced by d*Ih - p*If (E_loc)"""
        U = self.U
        B, A, kb = U.B, U.A, self.kb
        lam, lu, luu, w = self.fields(u, M)
        xi2 = self.xi2
        X = lam * w
        dM = np.diff(M)
        lc = 0.5 * (lam[1:] + lam[:-1])
        hn = self.h(lam)
        hc = 0.5 * (hn[1:] + hn[:-1])
        Ih = A * np.sum(dM * hc)
        If = np.sum(self.Vn * self.f(lam))
        if frozen is None:
            cIh = 2 * self.zeta * Ih / If
            cIf = -self.zeta * Ih**2 / If**2
        else:
            cIh, cIf = frozen[0], -frozen[1]
        gu = np.zeros_like(u)
        gM = np.zeros_like(M)
        fl = self.Wg * np.diff(u)
        gu[:-1] -= fl
        gu[1:] += fl
        dnode = 1 / (1 + lam)**2 + B * (v(w) + (1 - lam) * w**2) + B * kb * 3 * lam**2 * w**2 * xi2
        dnode = self.Vn * dnode + cIf * self.Vn * self.fl(lam)
        if getattr(self, 'gext', None) is not None:
            dnode = dnode + self.Vn * self.gext
        dX = np.diff(X)
        cw = 0.5 * B * kb * self.Wg
        dnode[:-1] += 0.5 * cw * dX**2 - cw * lc * 2 * dX * w[:-1]
        dnode[1:] += 0.5 * cw * dX**2 + cw * lc * 2 * dX * w[1:]
        dnode[:-1] += A * dM * (-0.5) + cIh * A * dM * 0.5 * self.hl(lam[:-1])
        dnode[1:] += A * dM * (-0.5) + cIh * A * dM * 0.5 * self.hl(lam[1:])
        gu += dnode * lu
        dw = self.Vn * B * (lam * vp(w) - (1 - lam)**2 * w + kb * 2 * lam**3 * w * xi2) * xi2
        dXdM = lam * xi2
        gM += dw
        gM[:-1] += -cw * lc * 2 * dX * dXdM[:-1]
        gM[1:] += cw * lc * 2 * dX * dXdM[1:]
        cell = A * (self.phic - lc) + cIh * A * hc
        gM[1:] += cell
        gM[:-1] -= cell
        return gu, gM

    def grads_I(self, u, M):
        """gradients of I_h and I_f wrt (u, M)"""
        A = self.U.A
        lam, lu, luu, w = self.fields(u, M)
        dM = np.diff(M)
        hn = self.h(lam)
        hc = 0.5 * (hn[1:] + hn[:-1])
        ghu = np.zeros_like(u)
        ghu[:-1] += A * dM * 0.5 * self.hl(lam[:-1]) * lu[:-1]
        ghu[1:] += A * dM * 0.5 * self.hl(lam[1:]) * lu[1:]
        ghM = np.zeros_like(M)
        ghM[1:] += A * hc
        ghM[:-1] -= A * hc
        gfu = self.Vn * self.fl(lam) * lu
        gfM = np.zeros_like(M)
        return ghu, ghM, gfu, gfM


def make_grid(Lkpc, rmax_kpc=4000.0, h_in=0.5, h_edge=0.25, edge=(140.0, 200.0), r_uni=300.0, n_geo=400):
    r1 = np.arange(0, edge[0], h_in)
    r2 = np.arange(edge[0], edge[1], h_edge)
    r3 = np.arange(edge[1], r_uni, h_in)
    r4 = np.geomspace(r_uni, rmax_kpc, n_geo)
    r = np.unique(np.round(np.concatenate([r1, r2, r3, r4]), 9))
    return r / Lkpc


# ---------------- Hessian and Newton solver ----------------
import scipy.sparse as sp
import scipy.sparse.linalg as spla


class Solver:
    """Newton on the discrete stationarity equations with fixed support [x_0, x_ic] (M_i = Mtot for i >= ic)."""

    def __init__(self, model, Mtot):
        self.m = model
        self.Mtot = Mtot

    def pack(self, u, M, ic):
        return np.concatenate([u[:-1], M[1:ic]])

    def unpack(self, z, ic, u_template, M_template):
        N = self.m.N
        u = np.zeros(N + 1)
        u[:-1] = z[:N]
        M = np.full(N + 1, self.Mtot)
        M[0] = 0.0
        M[1:ic] = z[N:]
        return u, M

    def gvec(self, u, M, ic, frozen=None):
        gu, gM = self.m.grad(u, M, frozen)
        return np.concatenate([gu[:-1], gM[1:ic]])

    def hess_loc(self, u, M, ic, frozen, eps=1e-7):
        """banded Hessian of E_loc (frozen d,p) by coloured finite differences (central)"""
        N = self.m.N
        nz = N + ic - 1
        rows, cols, vals = [], [], []
        # u variables: indices 0..N-1 (node i); M variables: N + (i-1) for node i in 1..ic-1
        for comp in (0, 1):
            for col in range(3):
                if comp == 0:
                    nodes = np.arange(col, N, 3)
                else:
                    nodes = np.arange(1 + col, ic, 3)
                if len(nodes) == 0:
                    continue
                up, Mp = u.copy(), M.copy()
                um, Mm = u.copy(), M.copy()
                if comp == 0:
                    sc = eps
                    up[nodes] += sc; um[nodes] -= sc
                else:
                    sc = eps * max(self.Mtot, 1e-12)
                    Mp[nodes] += sc; Mm[nodes] -= sc
                dg = (self.gvec(up, Mp, ic, frozen) - self.gvec(um, Mm, ic, frozen)) / (2 * sc)
                for n in nodes:
                    j = n if comp == 0 else N + n - 1
                    # rows affected: nodes n-1..n+1 (u and M)
                    for nn in (n - 1, n, n + 1):
                        if 0 <= nn < N:
                            rows.append(nn); cols.append(j); vals.append(dg[nn])
                        if 1 <= nn < ic:
                            r = N + nn - 1
                            rows.append(r); cols.append(j); vals.append(dg[r])
        H = sp.csc_matrix((vals, (rows, cols)), shape=(nz, nz))
        H = 0.5 * (H + H.T)
        return H.tocsc()

    def rank1(self, u, M, ic):
        P = self.m.energy(u, M, parts=True)
        ghu, ghM, gfu, gfM = self.m.grads_I(u, M)
        vv = np.concatenate([ghu[:-1] - P['bf'] * gfu[:-1], ghM[1:ic] - P['bf'] * gfM[1:ic]])
        c = 2 * self.m.zeta / P['If']
        return c, vv, P

    def newton(self, u, M, ic, tol=1e-11, maxit=60, verbose=False, umax=1.0):
        N = self.m.N
        for it in range(maxit):
            P = self.m.energy(u, M, parts=True)
            g = self.gvec(u, M, ic)
            gn = np.max(np.abs(g))
            if verbose:
                print(f'   it {it:2d} |g|={gn:.3e} E={P["E"]:.10f} p={P["p"]:.5f} d={P["d"]:.5f}')
            if gn < tol:
                break
            H = self.hess_loc(u, M, ic, (P['d'], P['p']))
            c, vv, _ = self.rank1(u, M, ic)
            lu = spla.splu(H)
            y1 = lu.solve(-g)
            y2 = lu.solve(vv)
            dz = y1 - y2 * (c * (vv @ y1)) / (1 + c * (vv @ y2))
            z0 = self.pack(u, M, ic)
            E0 = P['E']
            t = 1.0
            for _ in range(30):
                z = z0 + t * dz
                u1, M1 = self.unpack(z, ic, u, M)
                u1 = np.clip(u1, 0.0, umax)
                if np.all(M1 >= 0) and np.all(M1 * self.m.xi2 < 0.99) and np.isfinite(self.m.energy(u1, M1)):
                    g1 = self.gvec(u1, M1, ic)
                    if np.max(np.abs(g1)) < gn * (1 - 0.1 * t) or self.m.energy(u1, M1) < E0 - 1e-14:
                        break
                t *= 0.5
            u, M = u1, M1
        return u, M, gn

    def mu_profile(self, u, M):
        """chemical potential per cell (reduced, relative units): mu_j = sum_{k>j} dE/dM_k (all M free)"""
        gu, gM = self.m.grad(u, M)
        mu = np.cumsum(gM[::-1])[::-1]   # mu at node k = sum_{k'>=k}
        return mu[1:]   # mu_j for cell j = sum_{k>=j+1}


class ActiveSolver:
    """Newton-KKT on (u, cell masses dM_j >= 0 for j < J, Lambda) with an active set; dense linear algebra."""

    def __init__(self, model, Mtot, Rmax_kpc=400.0):
        self.m = model
        self.Mtot = Mtot
        r = model.x * model.U.Lkpc
        self.J = int(np.searchsorted(r, Rmax_kpc))
        self.S0 = Solver(model, Mtot)
        N, J = model.N, self.J
        T = np.zeros((N, J))
        for i in range(1, N + 1):
            T[i - 1, :min(i, J)] = 1.0
        self.T = T

    def M_of(self, dM):
        N = self.m.N
        M = np.zeros(N + 1)
        M[1:self.J + 1] = np.cumsum(dM)
        M[self.J + 1:] = M[self.J]
        return M

    def grad_cells(self, u, M, frozen=None):
        gu, gM = self.m.grad(u, M, frozen)
        gc = self.T.T @ gM[1:]
        return gu[:-1], gc

    def system(self, u, M):
        N = self.m.N
        P = self.m.energy(u, M, parts=True)
        H = self.S0.hess_loc(u, M, N + 1, (P['d'], P['p'])).toarray()
        Huu = H[:N, :N]; HuM = H[:N, N:]; HMM = H[N:, N:]
        Huc = HuM @ self.T
        Hcc = self.T.T @ HMM @ self.T
        ghu, ghM, gfu, gfM = self.m.grads_I(u, M)
        vu = ghu[:-1] - P['bf'] * gfu[:-1]
        vc = self.T.T @ (ghM[1:] - P['bf'] * gfM[1:])
        c = 2 * self.m.zeta / P['If']
        Huu = Huu + c * np.outer(vu, vu); Huc = Huc + c * np.outer(vu, vc); Hcc = Hcc + c * np.outer(vc, vc)
        return Huu, Huc, Hcc, P

    def solve(self, u, dM, act=None, tol=1e-11, maxit=200, verbose=False):
        N, J = self.m.N, self.J
        if act is None:
            act = dM > 0
        Lam = 0.0
        for it in range(maxit):
            M = self.M_of(dM)
            gu, gc = self.grad_cells(u, M)
            Sidx = np.where(act)[0]
            Lam = np.mean(gc[Sidx]) if it == 0 else Lam
            ru = gu; rc = gc[Sidx] - Lam; rm = dM.sum() - self.Mtot
            res = max(np.max(np.abs(ru)), np.max(np.abs(rc)) if len(rc) else 0, abs(rm))
            # multipliers of inactive cells
            ina = np.where(~act)[0]
            viol = ina[(gc[ina] - Lam) < -1e-9 * max(1, abs(Lam))]
            if verbose:
                print(f'  it {it} res={res:.2e} nact={act.sum()} viol={len(viol)} Lam={Lam:.6f}')
            if res < tol or (res < 1e-6 and len(viol) > 0 and it % 10 == 9):
                if len(viol) == 0 and res < tol:
                    break
                act[viol] = True
                continue
            Huu, Huc, Hcc, P = self.system(u, M)
            nS = len(Sidx)
            K = np.zeros((N + nS + 1, N + nS + 1))
            K[:N, :N] = Huu; K[:N, N:N + nS] = Huc[:, Sidx]; K[N:N + nS, :N] = Huc[:, Sidx].T
            K[N:N + nS, N:N + nS] = Hcc[np.ix_(Sidx, Sidx)]
            K[N:N + nS, -1] = -1; K[-1, N:N + nS] = 1
            rhs = -np.concatenate([ru, rc, [rm]])
            sol = np.linalg.solve(K, rhs)
            du = sol[:N]; ddm = sol[N:N + nS]; dL = sol[-1]
            # step limited by positivity
            t = 1.0
            neg = ddm < 0
            if np.any(neg):
                tt = -dM[Sidx][neg] / ddm[neg]
                t = min(1.0, tt.min())
            # backtracking on residual
            for _ in range(25):
                u1 = u.copy(); u1[:-1] = np.clip(u[:-1] + t * du, 0, 1)
                dM1 = dM.copy(); dM1[Sidx] = np.maximum(dM[Sidx] + t * ddm, 0)
                M1 = self.M_of(dM1)
                g1u, g1c = self.grad_cells(u1, M1)
                L1 = Lam + t * dL
                r1 = max(np.max(np.abs(g1u)), np.max(np.abs(g1c[Sidx] - L1)), abs(dM1.sum() - self.Mtot))
                if r1 < res * (1 - 1e-4 * t) or t < 1e-6:
                    break
                t *= 0.5
            u, dM, Lam = u1, dM1, L1
            # drop cells that hit zero
            hit = Sidx[dM[Sidx] <= 0]
            if len(hit):
                act[hit] = False
        M = self.M_of(dM)
        gu, gc = self.grad_cells(u, M)
        ina = np.where(~act)[0]
        self.kkt = float(np.min(gc[ina] - Lam)) if len(ina) else 0.0
        self.kkt_phys = self.kkt * self.m.U.Eu * G / (A0 * self.m.U.L**2)   # J/kg
        if self.kkt < -1e-9 * max(1, abs(Lam)):
            res = max(res, -self.kkt)
        return u, dM, M, act, Lam, res
