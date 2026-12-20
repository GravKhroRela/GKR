"""Dossier 1247 - verifier V. Helpers: K_u demanded object by object.

Units: kpc, km/s, Msun; stiffness K in Msun (km/s)^2/kpc (as lib1229/core), k = K/K_u,v27 with K_u,v27 = 4e29 J/m.
Re-uses (imports, no copy): 1102/V core.Obj and sparc.make, 1103/V prof (Read et al. 2019 profiles),
1237/V lib1237 (law charge), 1240/V lib1240 (satellite-in-host margin s_crit, satellite models, jacobi).

New here:
  * K_eff(q)/K_u,v27 = (l_c(q)/L)^2, l_c^2 = kappa/V''(q/a0), L = sqrt(K_u,v27/eps_Lambda)  (candidate form of E, [I]);
  * Hardy problem of the pole u = 0 with a RADIALLY VARYING stiffness K(r) = f * K_eff(q(r)) (shell-wise constant),
    f_crit = largest f for which u = 0 is still linearly unstable (object polarisable iff f < f_crit);
  * position of the critical mode (decisive radius) and the charge field q there.
"""
import sys
for p in ('/home/claude/gkr/dossier_1229/V', '/home/claude/gkr/dossier_1240/V', '/home/claude/gkr/dossier_1237/V', '/home/claude/gkr/dossier_1103/V',
          '/home/claude/gkr/dossier_1102/V'):
    if p not in sys.path:
        sys.path.append(p)
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq

import core                      # 1102/V : Obj, U1, law_q, DPEN, RHOBAR
from lib1229 import KU, KU_SI    # K_u,v27 = 4e29 J/m in Msun (km/s)^2/kpc

G = 4.30091e-6
A0 = core.A0                     # (km/s)^2/kpc
SIGS = 248.0
K1 = np.pi * SIGS**2 / (2 * G)   # K = K1 V_inf^2
V1 = np.sqrt(KU / K1)            # V_inf at k = 1 (16.62 km/s for 4e29 J/m)

# SI constants for the candidate length
G_SI = 6.6743e-11
KPC_M = 3.0857e19
EPS_L = (6 * 1.132e-10)**2 / (4 * np.pi * G_SI)       # 5.50e-10 J/m^3
L_V27 = np.sqrt(KU_SI / EPS_L) / KPC_M                 # kpc, 0.874 (protocol: 0.873)
KAPPA = 0.1                                            # kpc^2


def Vpp(p):
    """V''(p), p = q/a0 in [0, 1)"""
    p = np.clip(np.asarray(p, float), 0.0, 0.999999)
    s = np.sqrt(1 - p)
    return 1 / s + 1 / s**3 - 2


def ell_c(q):
    """l_c(q) = sqrt(kappa / V''(q)) in kpc ; q in (km/s)^2/kpc"""
    return np.sqrt(KAPPA / np.maximum(Vpp(np.asarray(q, float) / A0), 1e-300))


def keff(q, L=0.873):
    """candidate K_eff(q)/K_u,v27 = (l_c(q)/L)^2 (protocol convention L = 0.873 kpc)"""
    return np.minimum((ell_c(q) / L)**2, 1e8)


def k_of_V(V):
    return (V / V1)**2


def V_of_k(k):
    return V1 * np.sqrt(k)


# ---------------- Hardy problem with variable stiffness ----------------
def _matrices(o):
    """lumped matrices of core.Obj o on free nodes (last node fixed to 0)"""
    w = o.W / o.h**2                      # per shell
    P = -o.c[:-1] * o.A[:-1] * np.pi**2 / 2
    return w, P


def stiff(o, Kshell):
    n = len(o.r)
    w = o.W / o.h**2 * Kshell
    S = np.zeros((n, n))
    i = np.arange(n - 1)
    S[i, i] += w; S[i + 1, i + 1] += w; S[i, i + 1] -= w; S[i + 1, i] -= w
    return S[:-1, :-1]


def crit(o, Kshell):
    """largest factor f such that u = 0 is unstable with stiffness f*Kshell ; returns (f_crit, mode u)"""
    S = stiff(o, Kshell)
    P = np.diag(-o.c[:-1] * o.A[:-1] * np.pi**2 / 2)
    n = S.shape[0]
    nu, vec = eigh(P, S, subset_by_index=[n - 1, n - 1])
    return max(nu[0], 0.0), vec[:, 0]


def shell_q(o):
    return 0.5 * (o.q[1:] + o.q[:-1])


def analyse(o):
    """constant K and candidate K_eff(q): returns dict with k_crit, V_sp, f_crit (candidate), decisive radii and q"""
    one = np.ones(len(o.h))
    Kc, u = crit(o, one)                  # K in Msun (km/s)^2/kpc
    kc = Kc / KU
    qs = shell_q(o)
    ke = keff(qs)
    fc, ue = crit(o, ke * KU)
    out = dict(k_crit=kc, V_sp=np.sqrt(Kc / K1), f_crit=fc)
    for tag, uu in (('const', u), ('cand', ue)):
        uu = np.abs(np.append(uu, 0.0))
        wgt = o.c * uu**2 * np.maximum(-o.A, 0)     # where the gain acts on the mode
        j = np.argmax(uu)
        rm = np.sum(o.r * wgt) / np.sum(wgt)
        out['r_peak_' + tag] = o.r[j]
        out['r_mean_' + tag] = rm
        out['q_mean_' + tag] = np.interp(rm, o.r, o.q) / A0
        out['q_max_' + tag] = np.max(o.q[o.r <= 3 * rm]) / A0
    out['keff_at_qmean'] = keff(out['q_mean_cand'] * A0)
    out['keff_min'] = ke.min()
    return out


def obj_from_mass(r, M, name="", relaxed=True):
    """core.Obj from an enclosed charge-mass profile M(r) on grid r (r[0] = 0)"""
    dM = np.diff(M) / np.diff(r)
    rm = 0.5 * (r[1:] + r[:-1])
    rhoe = dM / (4 * np.pi * rm**2)
    rho = np.zeros_like(r)
    rho[1:-1] = 0.5 * (rhoe[1:] + rhoe[:-1]); rho[0] = rhoe[0]; rho[-1] = rhoe[-1]
    q = np.zeros_like(r); q[1:] = G * M[1:] / r[1:]**2
    return core.Obj(r, np.maximum(rho, 0), q, name, relaxed)


def edge_iso(V, thr=12.55):
    """radius where an isothermal of speed V reaches rho = thr * rhobar (1102/1237 edge convention for isolated dIrr)"""
    return V / np.sqrt(4 * np.pi * G * thr * core.RHOBAR)


def plummer_M(r, M, a):
    return M * r**3 / (r**2 + a**2)**1.5


def expsph_M(r, M, hg):
    x = r / hg
    return M * (1 - np.exp(-x) * (1 + x + x**2 / 2))


def law_charge_obj(Mstar, rh, Mgas, fgas=2.0, n=700, name="", Rmax=None):
    """polarised (lam = 1) law charge of a dwarf: stars Plummer a = rh, gas spherical exponential with
    half-mass radius fgas*rh (h = r_half/2.674) ; charge M_c = r^2 q_law(g_b)/G ; edge 12.55 rhobar of the
    asymptotic isothermal V_f = (G M_b a0)^(1/4)."""
    Mb = Mstar + Mgas
    Vf = (G * Mb * A0)**0.25
    R = edge_iso(Vf) if Rmax is None else Rmax
    r = np.concatenate([[0.0], np.geomspace(1e-4 * rh, R, n)])
    hg = fgas * rh / 2.674
    gb = G * (plummer_M(r[1:], Mstar, rh) + expsph_M(r[1:], Mgas, hg)) / r[1:]**2
    q = core.law_q(gb)
    M = np.zeros_like(r); M[1:] = r[1:]**2 * q / G
    M = np.maximum.accumulate(M)
    o = obj_from_mass(r, M, name)
    o.Vf, o.R, o.Mb = Vf, R, Mb
    return o


def iso_obj(V, rc, R, n=700, name=""):
    """pseudo-isothermal charge V^2 r^3/(r^2+rc^2)/G truncated at R"""
    r = np.concatenate([[0.0], np.geomspace(1e-4 * rc, R, n)])
    M = V**2 * r**3 / (r**2 + rc**2) / G
    return obj_from_mass(r, M, name)


# ---------------- satellite margin with a radially varying stiffness ----------------
def s_crit_var(qh, qs_of_r, rho_of_r, R, kfun=None, N=600, L=14):
    """Same problem as lib1240.s_crit (joint mode), but the stiffness is k(r)*K_u,v27 with k(r) = kfun(r) (radial).
    Gradient energy per Legendre order l, with w = r u: ang_l * Kc * int k(r) [ (w' - w/r)^2 + l(l+1) w^2/r^2 ] dr,
    discretised with k at shell midpoints (exact rewriting of int k |grad u|^2 r^2 dr). kfun=None -> k = 1."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    from lib1240 import dU1
    h_ = R / N
    rn = np.arange(0, N + 1) * h_                 # nodes 0..N ; w(0) = w(R) = 0
    r = rn[1:-1]
    n = len(r)
    rm = 0.5 * (rn[1:] + rn[:-1])                 # N midpoints
    km = np.ones(N) if kfun is None else kfun(rm)
    Kc = 4 * G * KU / np.pi
    # D: (N x n) maps interior w to (w' - w/r) at midpoints
    rows, cols, vals = [], [], []
    for j in range(N):                            # midpoint j between node j and j+1 (node index in 0..N)
        for node, dv in ((j, -1.0 / h_), (j + 1, 1.0 / h_)):
            if 1 <= node <= N - 1:
                rows.append(j); cols.append(node - 1); vals.append(dv - 0.5 / rm[j])
    Dm = sp.csr_matrix((vals, (rows, cols)), shape=(N, n))
    T = Dm.T @ sp.diags(km * h_) @ Dm
    kn = np.interp(r, rm, km)
    ang = [2.0 / (2 * l + 1) for l in range(L)]
    S = sp.block_diag([Kc * ang[l] * (T + l * (l + 1) * sp.diags(kn * h_ / r**2)) for l in range(L)]).tocsr()
    A = -dU1(qh) * qh / 4 * np.ones(n)
    B = dU1(qh) * qs_of_r(r) / 4
    Vb = sp.block_diag([ang[l] * sp.diags(A * h_) for l in range(L)]).tocsr()
    Bm = sp.diags(B * h_).tocsr()
    for l in range(L - 1):
        m = 2.0 * (l + 1) / ((2 * l + 1) * (2 * l + 3))
        blk = sp.lil_matrix((n * L, n * L))
        blk[l * n:(l + 1) * n, (l + 1) * n:(l + 2) * n] = m * Bm
        blk[(l + 1) * n:(l + 2) * n, l * n:(l + 1) * n] = m * Bm
        Vb = Vb + blk.tocsr()
    mu = spla.eigsh(-sp.csc_matrix(Vb), k=1, M=sp.csc_matrix(S), which='LA', return_eigenvectors=False)[0]
    return np.inf if mu <= 0 else 1.0 / mu


class NFWSat:
    """NFW total mass (M200, c, rho_crit h=0.674), charge = total - Hernquist baryons"""
    def __init__(self, M200, c, Mb=0.0, ab=2.0):
        rhoc = 277.5 * 0.674**2
        self.R200 = (3 * M200 / (4 * np.pi * 200 * rhoc))**(1 / 3)
        self.rs = self.R200 / c
        self.M200, self.c, self.Mb, self.ab = M200, c, Mb, ab
        self.mc = np.log(1 + c) - c / (1 + c)
    def m(self, x):
        return np.log(1 + x) - x / (1 + x)
    def Mtot(self, r):
        return self.M200 * self.m(np.asarray(r) / self.rs) / self.mc
    def qs(self, r):
        q = G * (self.Mtot(r) - self.Mb * r**2 / (r + self.ab)**2) / r**2
        return np.maximum(q, 0.0)
    def rho(self, r):
        x = r / self.rs
        rho0 = self.M200 / (4 * np.pi * self.rs**3 * self.mc)
        rb = self.Mb * self.ab / (2 * np.pi * r * (r + self.ab)**3)
        return np.maximum(rho0 / (x * (1 + x)**2) - rb, 0.0)
