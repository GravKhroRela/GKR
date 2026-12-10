#!/usr/bin/env python3
"""1113 V -- phantom charge sheet in the disc plane, vertical force near the Sun.

Solves the exact GKR law in axisymmetry (no cohesion):
    div[ V'(|q|) q_hat ] = div g_b ,   q = -grad chi  (irrotational)
i.e.  div( mu(|grad chi|) grad chi ) = 4 pi G rho_b ,  mu(q) = V'(q)/q,
    V'(q) = 2q[(1-q/a0)^(-1/2) - 1].
Total field g = g_b + q, charge density rho_c = -div q / 4 pi G.
Units: kpc, km/s, Msun.  a0 = 1.132e-10 m/s^2 (article v26).
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq

G = 4.30091e-6                       # kpc (km/s)^2 / Msun
A0 = 1.132e-10 * 3.0857e19 / 1e6     # (km/s)^2/kpc  -> 3493
PC2 = 1e6                            # pc^2 per kpc^2


# ---------------------------------------------------------------- the law
XC = 1 - 1e-2   # beyond q = XC*a0 the law is continued linearly (regularisation)


def _Vp_raw(q):
    x = q / A0
    return 2 * q * ((1 - x) ** -0.5 - 1)


def _Vpp_raw(q):
    x = q / A0
    return 2 * ((1 - x) ** -0.5 - 1) + x * (1 - x) ** -1.5


def Vp(q):
    q = np.asarray(q, float)
    qc = XC * A0
    qs = np.minimum(q, qc)
    return np.where(q <= qc, _Vp_raw(qs), _Vp_raw(qc) + _Vpp_raw(qc) * (q - qc))


def Vpp(q):
    q = np.asarray(q, float)
    qc = XC * A0
    return np.where(q <= qc, _Vpp_raw(np.minimum(q, qc)), _Vpp_raw(qc))


def Vp_inv(gb):
    """q such that V'(q) = gb ; via t: q = a0 t(2-t), V' = 2 a0 t^2(2-t)/(1-t)."""
    gb = np.atleast_1d(np.asarray(gb, float))
    out = np.empty_like(gb)
    for k, g in enumerate(gb.flat):
        if g <= 0:
            out.flat[k] = 0.0
            continue
        f = lambda t: 2 * A0 * t * t * (2 - t) / (1 - t) - g
        t = brentq(f, 0.0, 1 - 1e-14, xtol=1e-15)
        out.flat[k] = A0 * t * (2 - t)
    return out


def nu_law(gb):
    gb = np.atleast_1d(gb)
    return 1 + Vp_inv(gb) / gb


def mu_of_q(q):
    q = np.maximum(q, 1e-9)
    return Vp(q) / q


# ---------------------------------------------------------------- grid
def make_grid(Rmax=250.0, Zmax=250.0):
    re = np.concatenate([np.linspace(0, 20, 201), np.geomspace(20, Rmax, 61)[1:]])
    ze = np.concatenate([np.linspace(0, 0.6, 61), np.linspace(0.6, 3, 49)[1:],
                         np.geomspace(3, Zmax, 61)[1:]])
    return re, ze


class Grid:
    def __init__(self, re, ze):
        self.re, self.ze = re, ze
        self.rc = 0.5 * (re[1:] + re[:-1])
        self.zc = 0.5 * (ze[1:] + ze[:-1])
        self.nr, self.nz = len(self.rc), len(self.zc)
        self.dz = np.diff(ze)
        self.ar = 0.5 * np.diff(re ** 2)                  # z-face area / 2pi
        self.vol = np.outer(self.ar, self.dz)             # volume / 2pi (z>0 half)
        self.R, self.Z = np.meshgrid(self.rc, self.zc, indexing="ij")

    def idx(self, i, j):
        return i * self.nz + j


def assemble(g, muR, muZ, ubR, ubZ):
    """Finite-volume operator for div(mu grad u); muR: (nr+1,nz) at R faces,
    muZ: (nr,nz+1) at z faces.  Dirichlet u=ubR on R=Rmax, u=ubZ on z=Zmax.
    Zero flux at axis and midplane.  Returns matrix A and boundary rhs b
    such that A u + b = integral of div(mu grad u) over cell (/2pi)."""
    nr, nz = g.nr, g.nz
    rows, cols, vals = [], [], []
    b = np.zeros(nr * nz)
    # R faces
    for i in range(1, nr + 1):
        area = g.re[i] * g.dz                         # (nz,)
        if i < nr:
            d = g.rc[i] - g.rc[i - 1]
            c = muR[i] * area / d
            I0 = np.arange(nz) + (i - 1) * nz
            I1 = np.arange(nz) + i * nz
            rows += [I0, I0, I1, I1]; cols += [I1, I0, I0, I1]
            vals += [c, -c, c, -c]
        else:
            d = g.re[nr] - g.rc[nr - 1]
            c = muR[i] * area / d
            I0 = np.arange(nz) + (nr - 1) * nz
            rows += [I0]; cols += [I0]; vals += [-c]
            b[I0] += c * ubR
    # z faces
    for j in range(1, nz + 1):
        area = g.ar
        I0 = np.arange(nr) * nz + (j - 1)
        if j < nz:
            d = g.zc[j] - g.zc[j - 1]
            c = muZ[:, j] * area / d
            I1 = I0 + 1
            rows += [I0, I0, I1, I1]; cols += [I1, I0, I0, I1]
            vals += [c, -c, c, -c]
        else:
            d = g.ze[nz] - g.zc[nz - 1]
            c = muZ[:, j] * area / d
            rows += [I0]; cols += [I0]; vals += [-c]
            b[I0] += c * ubZ
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(nr * nz, nr * nz))
    return A, b


def gradients(g, u, ubR, ubZ):
    """Face gradients (dU/dR on R faces, dU/dz on z faces) and cell-centred grads."""
    nr, nz = g.nr, g.nz
    U = u.reshape(nr, nz)
    gR_f = np.zeros((nr + 1, nz)); gZ_f = np.zeros((nr, nz + 1))
    gR_f[1:nr] = (U[1:] - U[:-1]) / (g.rc[1:] - g.rc[:-1])[:, None]
    gR_f[nr] = (ubR - U[-1]) / (g.re[nr] - g.rc[-1])
    gZ_f[:, 1:nz] = (U[:, 1:] - U[:, :-1]) / (g.zc[1:] - g.zc[:-1])[None, :]
    gZ_f[:, nz] = (ubZ - U[:, -1]) / (g.ze[nz] - g.zc[-1])
    # cell centred (simple average of faces)
    gRc = 0.5 * (gR_f[1:] + gR_f[:-1])
    gZc = 0.5 * (gZ_f[:, 1:] + gZ_f[:, :-1])
    return gR_f, gZ_f, gRc, gZc


def face_mags(gR_f, gZ_f, gRc, gZc):
    nr, nz = gRc.shape
    # tangential at R faces: average of neighbouring cell-centred z-gradients
    tz = np.zeros((nr + 1, nz))
    tz[1:nr] = 0.5 * (gZc[1:] + gZc[:-1]); tz[0] = gZc[0]; tz[nr] = gZc[-1]
    tr = np.zeros((nr, nz + 1))
    tr[:, 1:nz] = 0.5 * (gRc[:, 1:] + gRc[:, :-1]); tr[:, 0] = gRc[:, 0]; tr[:, nz] = gRc[:, -1]
    return np.hypot(gR_f, tz), np.hypot(tr, gZ_f)


# ---------------------------------------------------------------- MW models
def density(g, m):
    """rho (Msun/kpc^3) on cells; each component renormalised to its mass."""
    R, Z = g.R, g.Z
    rho = np.zeros_like(R)
    comps = {}
    # stellar thin + thick, exponential in R and |z|
    for name, S0, Rd, hz in [("thin", m["Sthin"], m["Rd"], m["hthin"]),
                             ("thick", m["Sthick"], m["Rd_thick"], m["hthick"])]:
        r = S0 * np.exp(-(R - m["R0"]) / Rd) * np.exp(-Z / hz) / (2 * hz) * PC2
        comps[name] = r
    # gas: Sigma ~ exp(-R/Rg - Rm/R), normalised at R0
    Rg, Rm, hg = m["Rg"], m["Rm"], m["hg"]
    shape = lambda x: np.exp(-x / Rg - Rm / x)
    comps["gas"] = m["Sgas"] * shape(R) / shape(m["R0"]) * np.exp(-Z / hg) / (2 * hg) * PC2
    # bulge: Hernquist sphere
    r3 = np.hypot(R, Z); a = m["ab"]
    rb = m["Mb"] * a / (2 * np.pi * np.maximum(r3, 1e-3) * (r3 + a) ** 3)
    # renormalise bulge mass on the grid (both halves: factor 2 * 2pi)
    mb_grid = 2 * 2 * np.pi * np.sum(rb * g.vol)
    comps["bulge"] = rb * m["Mb"] / mb_grid
    for v in comps.values():
        rho += v
    return rho, comps


def bc_values(g, Mtot, kind):
    """Dirichlet values on outer boundaries: spherical solution for total mass."""
    rR = np.hypot(g.re[-1], g.zc)          # R=Rmax boundary points
    rZ = np.hypot(g.rc, g.ze[-1])          # z=Zmax boundary points
    if kind == "newton":
        return -G * Mtot / rR, -G * Mtot / rZ
    # chi(r) = int q dr, q = Vp_inv(GM/r^2), reference at r = 100
    rr = np.geomspace(100, 600, 400)
    qq = Vp_inv(G * Mtot / rr ** 2)
    chi = np.concatenate([[0], np.cumsum(0.5 * (qq[1:] + qq[:-1]) * np.diff(rr))])
    return np.interp(rR, rr, chi), np.interp(rZ, rr, chi)


def solve(g, rho, Mtot, nonlinear=True, it_max=120, tol=1e-6, verbose=False):
    src = 4 * np.pi * G * rho * g.vol         # integral of 4piG rho over cell (/2pi)
    src = src.ravel()
    ubR, ubZ = bc_values(g, Mtot, "newton")
    one_R = np.ones((g.nr + 1, g.nz)); one_Z = np.ones((g.nr, g.nz + 1))
    A, b = assemble(g, one_R, one_Z, ubR, ubZ)
    phi = spla.spsolve(A.tocsc(), src - b)
    if not nonlinear:
        return phi, (ubR, ubZ)
    # Newtonian field magnitude -> algebraic initial guess (scalar amplification)
    gR_f, gZ_f, gRc, gZc = gradients(g, phi, ubR, ubZ)
    mR, mZ = face_mags(gR_f, gZ_f, gRc, gZc)
    muR = mR / np.maximum(Vp_inv(mR.ravel()).reshape(mR.shape), 1e-12)
    muZ = mZ / np.maximum(Vp_inv(mZ.ravel()).reshape(mZ.shape), 1e-12)
    cbR, cbZ = bc_values(g, Mtot, "law")
    # step 0: Picard step from the algebraic (scalar-amplification) guess
    A, b = assemble(g, muR, muZ, cbR, cbZ)
    chi = spla.spsolve(A.tocsc(), src - b)
    # then majorised Newton: precondition with the longitudinal stiffness V''
    # (upper bound of the Jacobian: V'' >= V'/q), monotone energy descent.
    res0 = None
    for it in range(it_max):
        gR_f, gZ_f, gRc, gZc = gradients(g, chi, cbR, cbZ)
        qR, qZ = face_mags(gR_f, gZ_f, gRc, gZc)
        mR, mZ = mu_of_q(qR), mu_of_q(qZ)
        A, b = assemble(g, mR, mZ, cbR, cbZ)
        r = A @ chi + b - src
        far = (np.hypot(g.R, g.Z) > 1.0).ravel()
        rn = np.linalg.norm(r[far]) / np.linalg.norm(src[far])
        if res0 is None: res0 = rn
        if verbose:
            print(f"   it {it:2d}  |res|/|src| = {rn:.3e}")
        if rn < tol:
            break
        sR = np.maximum(Vpp(qR), mR)
        sZ = np.maximum(Vpp(qZ), mZ)
        J, _ = assemble(g, sR, sZ, 0*cbR, 0*cbZ)
        d = spla.spsolve(J.tocsc(), -r)
        trial = chi + d
        chi = trial
    return phi, (ubR, ubZ), chi, (cbR, cbZ), it


def interp_R(g, field_on_cells, R0):
    return np.array([np.interp(R0, g.rc, field_on_cells[:, j]) for j in range(g.nz)])


def analyse(g, m, rho, comps, phi, bphi, chi, bchi, label, out):
    R0 = m["R0"]
    gR_f, gZ_f, gRc, gZc = gradients(g, phi, *bphi)          # grad phi_b = -g_b
    qR_f, qZ_f, qRc, qZc = gradients(g, chi, *bchi)          # grad chi  = -q
    # z-face values at R0 (vertical forces at cell z-faces)
    j11 = np.argmin(np.abs(g.ze - 1.1))
    Kb = np.interp(R0, g.rc, gZ_f[:, j11])                  # K_z baryons = dphi/dz
    Kq = np.interp(R0, g.rc, qZ_f[:, j11])                  # K_z charge
    Kt = Kb + Kq
    # radial accelerations at midplane cell near R0
    gbR0 = np.interp(R0, g.rc, gRc[:, 0]); qR0 = np.interp(R0, g.rc, qRc[:, 0])
    Vb = np.sqrt(R0 * gbR0); Vt = np.sqrt(R0 * (gbR0 + qR0))
    # charge density from divergence (cell integral of div(grad chi) = 4piG rho_c * vol)
    one_R = np.ones((g.nr + 1, g.nz)); one_Z = np.ones((g.nr, g.nz + 1))
    A, b = assemble(g, one_R, one_Z, *bchi)
    lap = (A @ chi + b).reshape(g.nr, g.nz) / g.vol             # = laplacian chi
    rho_c = lap / (4 * np.pi * G)                               # Msun/kpc^3
    # column densities at R0, |z|<Z
    def col(field, Z):
        jj = g.ze[1:] <= Z + 1e-9
        prof = interp_R(g, field, R0)
        return 2 * np.sum(prof[jj] * g.dz[jj]) / PC2
    Sb11 = col(rho, 1.1); Sb_inf = col(rho, 250)
    Sc11 = col(rho_c, 1.1); Sc_sheet = col(rho_c, 0.3) ; Sc_inf_slab = Sc11
    # round part: charge density at |z| = 1.0-1.1 kpc extrapolated to slab
    prof_c = interp_R(g, rho_c, R0)
    rho_round = np.interp(1.05, g.zc, prof_c)
    Sround = rho_round * 2.2 / PC2
    # dV^2/dR (total) at R0 for the Poisson radial term
    VtR = np.sqrt(np.maximum(g.rc * (gRc[:, 0] + qRc[:, 0]), 0))
    dVdR = np.interp(R0, g.rc, np.gradient(VtR, g.rc))
    # scalar amplification estimate: nu(|g_N|) * K_Nz at 1.1
    gbmag = np.hypot(gbR0, Kb)
    nu11 = nu_law(gbmag)[0]
    # thin layer exact jump formula: Sigma_ph = (nu(|W|)-1) Sigma_b with W ~ g_b
    gbz0 = 2 * np.pi * G * Sb_inf * PC2
    nu0 = nu_law(np.hypot(gbR0, gbz0))[0]
    # min charge density anywhere inside 30 kpc
    msk = (g.R < 30) & (g.Z < 30)
    rmin = rho_c[msk].min()
    imin = np.unravel_index(np.argmin(np.where(msk, rho_c, np.inf)), rho_c.shape)
    # curl-free check: compare q with algebraic nu(|g_b|)
    qalg = Vp_inv(np.array([np.hypot(gbR0, Kb)]))[0] * Kb / np.hypot(gbR0, Kb)
    lines = [
        f"== {label}",
        f"  R0={R0}  local Sigma_b(all z)={Sb_inf:.1f}  Sigma_b(|z|<1.1)={Sb11:.1f} Msun/pc2",
        f"  V_c: Newton(baryons)={Vb:.1f}  GKR={Vt:.1f} km/s   dV_c/dR(GKR)={dVdR:.2f} km/s/kpc",
        f"  K_z(1.1)/2piG : baryons={Kb/(2*np.pi*G)/PC2:.1f}  charge={Kq/(2*np.pi*G)/PC2:.1f}  "
        f"TOTAL={Kt/(2*np.pi*G)/PC2:.1f} Msun/pc2",
        f"  true column |z|<1.1: baryons {Sb11:.1f} + charge {Sc11:.1f} = {Sb11+Sc11:.1f} "
        f"(charge |z|<0.3: {Sc_sheet:.1f}; round-part estimate rho(1.05kpc)*2.2 = {Sround:.1f}; "
        f"rho_c(1.05)={rho_round/1e9:.4f} Msun/pc3, rho_c(0)={prof_c[0]/1e9:.4f})",
        f"  check: nu(|g_b| at 1.1)={nu11:.3f}, nu*K_Nz/2piG={nu11*Kb/(2*np.pi*G)/PC2:.1f}; "
        f"q_z exact/algebraic at 1.1 = {Kq/qalg:.3f}",
        f"  thin-layer formula: nu(|g_b(0+)|)={nu0:.3f} -> (nu-1)Sigma_b={(nu0-1)*Sb_inf:.1f}",
        f"  min rho_c (R,z<30) = {rmin/1e9:.2e} Msun/pc3 at R={g.rc[imin[0]]:.2f}, z={g.zc[imin[1]]:.2f}",
    ]
    for L in lines:
        print(L); out.append(L)
    return dict(Kt=Kt / (2 * np.pi * G) / PC2, Kb=Kb / (2 * np.pi * G) / PC2,
                Vt=Vt, Vb=Vb, col=Sb11 + Sc11, rho_c=rho_c, gRc=gRc, qRc=qRc, gZf=gZ_f, qZf=qZ_f)


BASE = dict(R0=8.2, Sthin=28.4, Rd=2.6, hthin=0.30, Sthick=5.0, Rd_thick=2.6, hthick=0.9,
            Sgas=13.7, Rg=7.0, Rm=4.0, hg=0.10, Mb=1.0e10, ab=0.5)


def total_mass(g, rho):
    return 2 * 2 * np.pi * np.sum(rho * g.vol)


if __name__ == "__main__":
    out = []
    def P(*L):
        for x in L:
            print(x); out.append(x)
    g = Grid(*make_grid())
    P(f"grid {g.nr} x {g.nz};  a0 = {A0:.1f} (km/s)^2/kpc;  a0/2piG = "
      f"{A0/(2*np.pi*G)/PC2:.1f} Msun/pc2 ;  a0/4piG = {A0/(4*np.pi*G)/PC2:.1f}")
    # ---- analytic: nu at the Sun fixed by the observed rotation curve
    P("", "== Analytic: nu_sun from V_c (law, curl neglected)")
    for Vc in [218.0, 229.0, 240.0]:
        gt = Vc ** 2 / 8.2
        q = brentq(lambda x: x + Vp(x) - gt, 1e-6, A0 * XC)
        gN = gt - q
        P(f"  V_c={Vc:.0f}: g={gt:.0f}={gt/A0:.3f} a0, q={q:.0f}, g_N={gN:.0f} -> nu={gt/gN:.3f}, "
          f"V_b={np.sqrt(gN*8.2):.1f} km/s ; mu=V'/q={Vp(q)/q:.3f}, V''={Vpp(q):.3f}, "
          f"l_perp=sqrt(kappa/mu)={np.sqrt(0.1/(Vp(q)/q)):.3f} kpc, l_par={np.sqrt(0.1/Vpp(q)):.3f} kpc")
    models = [
        ("A  McKee (stars 33.4, gas 13.7), Rd=2.6, bulge 1.0e10", dict()),
        ("B  McKee, Rd=2.15", dict(Rd=2.15, Rd_thick=2.15)),
        ("C  B&R stars 38, Rd=2.15, bulge 1.0e10", dict(Rd=2.15, Rd_thick=2.15, Sthin=32.3, Sthick=5.7)),
        ("D  McKee, Rd=2.0, bulge 1.5e10", dict(Rd=2.0, Rd_thick=2.0, Mb=1.5e10)),
        ("E  McKee, Rd=1.9, bulge 1.8e10", dict(Rd=1.9, Rd_thick=1.9, Mb=1.8e10)),
        ("F  McKee-1sig (stars 30.4, gas 12.1), Rd=2.0, bulge 1.5e10",
         dict(Sthin=25.8, Sthick=4.6, Sgas=12.1, Rd=2.0, Rd_thick=2.0, Mb=1.5e10)),
        ("G  B&R stars 38, Rd=2.4, bulge 1.5e10", dict(Rd=2.4, Rd_thick=2.4, Sthin=32.3, Sthick=5.7, Mb=1.5e10)),
    ]
    res = {}
    for lab, mod in models:
        m = dict(BASE); m.update(mod)
        rho, comps = density(g, m)
        M = total_mass(g, rho)
        phi, bphi, chi, bchi, nit = solve(g, rho, M, it_max=40)
        P("", f"  [M_b = {M:.3e} Msun ; M_disc* = {total_mass(g, comps['thin']+comps['thick']):.2e}]")
        r = analyse(g, m, rho, comps, phi, bphi, chi, bchi, lab, out)
        res[lab] = r
        if lab[0] in "AD":
            P("   R   Sig_b  Sig_c(<0.3) Sig_c(<1.1)  rho_c(0)/rho_c(1.05)  q(0)  mu  V''  "
              "omega_bulk  omega_sheet(k=2/R)  Omega   [km/s/kpc]")
            for Rx in [2, 3, 4, 5, 6, 8, 10, 12, 15]:
                pr = interp_R(g, r["rho_c"], Rx); pb = interp_R(g, rho, Rx)
                s03 = 2 * np.sum(pr[g.ze[1:] <= 0.3] * g.dz[g.ze[1:] <= 0.3]) / PC2
                s11 = 2 * np.sum(pr[g.ze[1:] <= 1.1] * g.dz[g.ze[1:] <= 1.1]) / PC2
                sb = 2 * np.sum(pb * g.dz) / PC2
                qq = np.interp(Rx, g.rc, r["qRc"][:, 0])
                gg = np.interp(Rx, g.rc, r["gRc"][:, 0]) + qq
                Om = np.sqrt(gg / Rx)
                mu = Vp(qq) / qq; vpp = Vpp(qq)
                wb = np.sqrt(4 * np.pi * G * pr[0] * vpp)
                ws = np.sqrt(vpp * 2 * np.pi * G * s03 * PC2 * 2 / Rx)
                P(f"  {Rx:4.1f} {sb:7.1f} {s03:8.1f} {s11:8.1f} {pr[0]/max(np.interp(1.05, g.zc, pr),1e-30):9.2f}"
                  f" {qq:7.0f} {mu:5.2f} {vpp:5.2f} {wb:8.1f} {ws:8.1f} {Om:7.1f}")
            # sheet mass inside 10 and 15 kpc (|z|<0.3) and charge mass (all) within same cylinders
            for Rl in [8.0, 15.0]:
                ii = g.rc < Rl
                jj = g.ze[1:] <= 0.3
                Ms = 2 * 2 * np.pi * np.sum((r["rho_c"] * g.vol)[np.ix_(ii, jj)])
                Mc = 2 * 2 * np.pi * np.sum((r["rho_c"] * g.vol)[np.ix_(ii, g.zc < Rl)])
                P(f"  charge |z|<0.3, R<{Rl:.0f}: {Ms:.2e} ; charge in cylinder R,|z|<{Rl:.0f}: {Mc:.2e}"
                  f" ; fraction in sheet {Ms/Mc:.2f}")
    P("", "== Summary (Kz/2piG at 1.1 kpc vs Bovy&Rix 68+-4 ; Holmberg&Flynn 74+-6)")
    for lab, r in res.items():
        P(f"  {lab[:2]} V_c={r['Vt']:.1f}  Kz/2piG={r['Kt']:.1f}  col(|z|<1.1)={r['col']:.1f}  "
          f"BR: {(r['Kt']-68)/4:+.1f} sig ; HF: {(r['Kt']-74)/6:+.1f} sig")
    with open("/home/claude/gkr/dossier_1113/V/out_v1113.txt", "w") as f:
        f.write("\n".join(out) + "\n")
