#!/usr/bin/env python3
"""1120 V -- exact axisymmetric GKR field of the charge vs. the algebraic law.

Adapted from /home/claude/gkr/dossier_1113/V/v1113.py (1113 V solver):
    div[ V'(|q|) q_hat ] = div g_b ,  q = -grad chi (irrotational),
    i.e. div( mu(|grad chi|) grad chi ) = 4 pi G rho_b ,  mu = V'(q)/q,
    V'(q) = 2q[(1-q/a0)^(-1/2) - 1]   (article v26, a0 = 1.132e-10 m/s^2).
Changes w.r.t. 1113: grid in units of R_d (scale-free problem), generic exponential
disc(s) + Hernquist bulge, consistent inverse of the *regularised* law for the algebraic
comparison, convergence monitored on the field (not only the residual).
Units: kpc, km/s, Msun.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq

G = 4.30091e-6
A0 = 1.132e-10 * 3.0857e19 / 1e6     # 3493 (km/s)^2/kpc
PC2 = 1e6
XC = 1 - 1e-3                        # law continued linearly above q = XC a0


def _Vp(q):
    x = q / A0
    return 2 * q * ((1 - x) ** -0.5 - 1)


def _Vpp(q):
    x = q / A0
    return 2 * ((1 - x) ** -0.5 - 1) + x * (1 - x) ** -1.5


QC = XC * A0
VPC, VPPC = _Vp(QC), _Vpp(QC)


def Vp(q):
    q = np.asarray(q, float)
    qs = np.minimum(q, QC)
    return np.where(q <= QC, _Vp(qs), VPC + VPPC * (q - QC))


def Vpp(q):
    q = np.asarray(q, float)
    return np.where(q <= QC, _Vpp(np.minimum(q, QC)), VPPC)


# tabulated inverse of the regularised V'
_qt = np.concatenate([A0 * np.geomspace(1e-9, 1e-3, 200)[:-1],
                      A0 * (1 - np.geomspace(1, 1 - XC, 3000))])
_qt = np.unique(np.concatenate([_qt, [QC]]))
_gt = Vp(_qt)


def Vp_inv(g):
    g = np.asarray(g, float)
    out = np.interp(np.log(np.maximum(g, 1e-30)), np.log(_gt), _qt)
    hi = g > VPC
    out = np.where(hi, QC + (g - VPC) / VPPC, out)
    lo = g < _gt[0]
    out = np.where(lo, np.sqrt(np.maximum(g, 0) * A0), out)   # V' ~ q^2/a0
    return out


def mu_of_q(q):
    q = np.maximum(q, 1e-12)
    return Vp(q) / q


class Grid:
    def __init__(self, Rd=3.0, fine=1.0):
        n1 = int(240 * fine)
        re = np.concatenate([np.linspace(0, 8 * Rd, n1 + 1),
                             np.geomspace(8 * Rd, 100 * Rd, int(50 * fine) + 1)[1:]])
        nz1 = int(60 * fine)
        ze = np.concatenate([np.linspace(0, 0.2 * Rd, nz1 + 1),
                             np.linspace(0.2 * Rd, 1.0 * Rd, int(40 * fine) + 1)[1:],
                             np.geomspace(1.0 * Rd, 100 * Rd, int(60 * fine) + 1)[1:]])
        self.re, self.ze = re, ze
        self.rc = 0.5 * (re[1:] + re[:-1]); self.zc = 0.5 * (ze[1:] + ze[:-1])
        self.nr, self.nz = len(self.rc), len(self.zc)
        self.dz = np.diff(ze); self.ar = 0.5 * np.diff(re ** 2)
        self.vol = np.outer(self.ar, self.dz)
        self.R, self.Z = np.meshgrid(self.rc, self.zc, indexing="ij")


def assemble(g, muR, muZ, ubR, ubZ):
    """Finite-volume div(mu grad u) (copied from 1113 V)."""
    nr, nz = g.nr, g.nz
    rows, cols, vals = [], [], []
    b = np.zeros(nr * nz)
    for i in range(1, nr + 1):
        area = g.re[i] * g.dz
        if i < nr:
            d = g.rc[i] - g.rc[i - 1]; c = muR[i] * area / d
            I0 = np.arange(nz) + (i - 1) * nz; I1 = np.arange(nz) + i * nz
            rows += [I0, I0, I1, I1]; cols += [I1, I0, I0, I1]; vals += [c, -c, c, -c]
        else:
            d = g.re[nr] - g.rc[nr - 1]; c = muR[i] * area / d
            I0 = np.arange(nz) + (nr - 1) * nz
            rows += [I0]; cols += [I0]; vals += [-c]; b[I0] += c * ubR
    for j in range(1, nz + 1):
        area = g.ar; I0 = np.arange(nr) * nz + (j - 1)
        if j < nz:
            d = g.zc[j] - g.zc[j - 1]; c = muZ[:, j] * area / d; I1 = I0 + 1
            rows += [I0, I0, I1, I1]; cols += [I1, I0, I0, I1]; vals += [c, -c, c, -c]
        else:
            d = g.ze[nz] - g.zc[nz - 1]; c = muZ[:, j] * area / d
            rows += [I0]; cols += [I0]; vals += [-c]; b[I0] += c * ubZ
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(nr * nz, nr * nz))
    return A, b


def gradients(g, u, ubR, ubZ):
    nr, nz = g.nr, g.nz
    U = u.reshape(nr, nz)
    gR_f = np.zeros((nr + 1, nz)); gZ_f = np.zeros((nr, nz + 1))
    gR_f[1:nr] = (U[1:] - U[:-1]) / (g.rc[1:] - g.rc[:-1])[:, None]
    gR_f[nr] = (ubR - U[-1]) / (g.re[nr] - g.rc[-1])
    gZ_f[:, 1:nz] = (U[:, 1:] - U[:, :-1]) / (g.zc[1:] - g.zc[:-1])[None, :]
    gZ_f[:, nz] = (ubZ - U[:, -1]) / (g.ze[nz] - g.zc[-1])
    gRc = 0.5 * (gR_f[1:] + gR_f[:-1]); gZc = 0.5 * (gZ_f[:, 1:] + gZ_f[:, :-1])
    return gR_f, gZ_f, gRc, gZc


def face_mags(gR_f, gZ_f, gRc, gZc):
    nr, nz = gRc.shape
    tz = np.zeros((nr + 1, nz))
    tz[1:nr] = 0.5 * (gZc[1:] + gZc[:-1]); tz[0] = gZc[0]; tz[nr] = gZc[-1]
    tr = np.zeros((nr, nz + 1))
    tr[:, 1:nz] = 0.5 * (gRc[:, 1:] + gRc[:, :-1]); tr[:, 0] = gRc[:, 0]; tr[:, nz] = gRc[:, -1]
    return np.hypot(gR_f, tz), np.hypot(tr, gZ_f)


def density(g, comps):
    """comps: list of dicts. kind 'exp': S0 (Msun/pc2), Rd, hz (exp vertical) [, Rhole];
    kind 'hern': M, a ; kind 'plummer': M, a (spherical validation)."""
    R, Z = g.R, g.Z
    rho = np.zeros_like(R)
    for c in comps:
        if c["kind"] == "exp":
            S = c["S0"] * PC2 * np.exp(-R / c["Rd"])
            if c.get("Rhole", 0) > 0:
                S = S * np.exp(-c["Rhole"] / np.maximum(R, 1e-3))
            rho += S * np.exp(-Z / c["hz"]) / (2 * c["hz"])
        elif c["kind"] in ("hern", "plummer"):
            r = np.hypot(R, Z); a = c["a"]
            if c["kind"] == "hern":
                rb = c["M"] * a / (2 * np.pi * np.maximum(r, 1e-4) * (r + a) ** 3)
            else:
                rb = 3 * c["M"] / (4 * np.pi * a ** 3) * (1 + (r / a) ** 2) ** -2.5
            rb *= c["M"] / (4 * np.pi * np.sum(rb * g.vol))
            rho += rb
    return rho


def total_mass(g, rho):
    return 4 * np.pi * np.sum(rho * g.vol)


def bc_values(g, Mtot, kind):
    rR = np.hypot(g.re[-1], g.zc); rZ = np.hypot(g.rc, g.ze[-1])
    if kind == "newton":
        return -G * Mtot / rR, -G * Mtot / rZ
    rr = np.geomspace(0.5 * g.re[-1], 3 * g.re[-1], 600)
    qq = Vp_inv(G * Mtot / rr ** 2)
    chi = np.concatenate([[0], np.cumsum(0.5 * (qq[1:] + qq[:-1]) * np.diff(rr))])
    return np.interp(rR, rr, chi), np.interp(rZ, rr, chi)


def solve(g, rho, it_max=200, tol=1e-9, verbose=False):
    Mtot = total_mass(g, rho)
    src = (4 * np.pi * G * rho * g.vol).ravel()
    ubR, ubZ = bc_values(g, Mtot, "newton")
    oR = np.ones((g.nr + 1, g.nz)); oZ = np.ones((g.nr, g.nz + 1))
    A, b = assemble(g, oR, oZ, ubR, ubZ)
    phi = spla.spsolve(A.tocsc(), src - b)
    gR_f, gZ_f, gRc, gZc = gradients(g, phi, ubR, ubZ)
    mR, mZ = face_mags(gR_f, gZ_f, gRc, gZc)
    muR = mR / np.maximum(Vp_inv(mR), 1e-12); muZ = mZ / np.maximum(Vp_inv(mZ), 1e-12)
    cbR, cbZ = bc_values(g, Mtot, "law")
    A, b = assemble(g, muR, muZ, cbR, cbZ)
    chi = spla.spsolve(A.tocsc(), src - b)
    hist = []
    for it in range(it_max):
        gR_f, gZ_f, gRc, gZc = gradients(g, chi, cbR, cbZ)
        qR, qZ = face_mags(gR_f, gZ_f, gRc, gZc)
        mR, mZ = mu_of_q(qR), mu_of_q(qZ)
        A, b = assemble(g, mR, mZ, cbR, cbZ)
        r = A @ chi + b - src
        rn = np.linalg.norm(r) / np.linalg.norm(src)
        # majorised Newton step (1113): stiffness max(V'', mu)
        sR = np.maximum(Vpp(qR), mR); sZ = np.maximum(Vpp(qZ), mZ)
        J, _ = assemble(g, sR, sZ, 0 * cbR, 0 * cbZ)
        d = spla.spsolve(J.tocsc(), -r)
        chi = chi + d
        # change of midplane radial field
        dq = np.max(np.abs(gradients(g, d, 0 * cbR, 0 * cbZ)[2][:, 0]) /
                    np.maximum(np.abs(gRc[:, 0]), 1e-30)
                    * (g.rc < 10 * 3))
        hist.append((it, rn, dq))
        if verbose:
            print(f"   it {it:3d} res {rn:.2e}  max|d q_R|/q_R (midplane, R<30) {dq:.2e}")
        if dq < tol:
            break
    return dict(phi=phi, bphi=(ubR, ubZ), chi=chi, bchi=(cbR, cbZ), hist=hist, M=Mtot)


def midplane(g, sol):
    """Midplane radial accelerations (outward-positive magnitudes): g_bR, q_R exact, q_alg."""
    _, _, gRc, gZc = gradients(g, sol["phi"], *sol["bphi"])     # grad phi = -g_b
    _, _, qRc, qZc = gradients(g, sol["chi"], *sol["bchi"])     # grad chi = -q
    gbR = gRc[:, 0]; gbZ = gZc[:, 0]
    qR = qRc[:, 0]
    q_alg = Vp_inv(np.abs(gbR))
    return gbR, qR, q_alg, gbZ
