"""V-839 : phase souple bornee par le rayon de splashback. Ecrit par V, aucun E/ lu.
Reutilise v838 (projection, 2-halo, ST) et v837cos (BBKS, ST, croissance)."""
import sys
sys.path.insert(0, 'calculs/839_splashback/V')
import glob, os
import numpy as np
from scipy.optimize import brentq
import vbase as vb
import v837cos as cs
import v838 as V
from v838 import G, MS, MPC, load_rar, load_fig3, chi2, halo, M_loi, Mfun, DSigma, b_ST

KPC = 3.0857e19
GAM = {'0,5': 0.5, '1,5': 1.5, '3': 3.0}


def Om_z(z):
    return vb.OMM * (1 + z)**3 / (vb.OMM * (1 + z)**3 + vb.OML)


def R200m_of(H, z):
    """rayon ou la densite moyenne NFW = 200 rho_m(z) (physique)"""
    rm = 200 * vb.OMM * vb.RHOC0 * (1 + z)**3
    f = lambda r: H.M(np.array([r]))[0] - 4 * np.pi / 3 * rm * r**3
    return brentq(f, 0.2 * H.R200, 10 * H.R200, rtol=1e-12)


def Rsp_of(H, z, Gam):
    return 0.54 * (1 + 0.53 * Om_z(z)) * (1 + 1.36 * np.exp(-Gam / 3.04)) * R200m_of(H, z)


def Mfun_S(Mgal, H, Rw):
    Mw = M_loi(np.array([Rw]), Mgal)[0]; MNw = H.M(np.array([Rw]))[0]

    def f(r):
        r = np.asarray(r, float)
        return np.where(r <= Rw, M_loi(r, Mgal), Mw + H.M(r) - MNw)
    return f


def fsat_vec(Rphys_m, fs):
    return np.where(Rphys_m > 0.3 * MPC, fs, 1.0)


# ======================================================== partie A
def partA(Gam=1.5, zsp=0.22, out=print):
    res = {}
    # ---- D1, D2
    for stem, lab in [('Fig-4-C1_RAR-GAMA-isolated', 'D1'), ('Fig-4-5-C1_RAR-KiDS-isolated', 'D2')]:
        x, esd, C = load_rar(stem)
        Mg = 10**10.69; H = halo(Mg); b, nu = b_ST(H.M200)
        R = np.sqrt(G * Mg * MS / x)
        Rsp = Rsp_of(H, zsp, Gam)
        out(f"{lab}: R200c = {H.R200/KPC:.1f} kpc, R200m = {R200m_of(H, zsp)/KPC:.1f} kpc, R_sp = {Rsp/KPC:.1f} kpc "
            f"(R_sp/R200c = {Rsp/H.R200:.4f}), b_ST = {b:.4f} ; pts > R_sp : {(R > Rsp).sum()} / {len(R)} ; pts > 0,3 Mpc : {(R > 0.3*MPC).sum()}")
        dS = DSigma(R, Mfun_S(Mg, H, Rsp), Rsp)
        dL = DSigma(R, Mfun('L', Mg, H))
        d2 = V.DS2h_unit(R)
        for bl, bb in [('bST', b), ('b0', 0.0)]:
            for fs in (1.0, 1.3):
                fv = fsat_vec(R, fs)
                for m, d1 in (('S', dS), ('L', dL)):
                    res[(lab, bl, fs, m)] = chi2(fv * (d1 + bb * d2), esd, C)
                    # variante : f_sat sur le seul terme a un halo
                    res[(lab, bl, fs, m, '1h')] = chi2(fv * d1 + bb * d2, esd, C)
    # ---- D3
    R, esd, C, tr = load_fig3()
    dS = np.empty(len(R)); dL = np.empty(len(R)); d2b = np.empty(len(R))
    for k, lm in enumerate([9.4, 10.45, 10.7, 10.9]):
        s = tr == k; Mg = 1.3 * 10**lm; H = halo(Mg); b, nu = b_ST(H.M200)
        Rk = R[s] * MPC; Rsp = Rsp_of(H, zsp, Gam)
        out(f"D3 tranche {k+1}: R200c = {H.R200/KPC:.1f} kpc, R_sp = {Rsp/KPC:.1f} kpc (R_sp/R200c = {Rsp/H.R200:.4f}), b_ST = {b:.4f} ; pts > R_sp : {(Rk > Rsp).sum()}/{s.sum()}")
        dS[s] = DSigma(Rk, Mfun_S(Mg, H, Rsp), Rsp)
        dL[s] = DSigma(Rk, Mfun('L', Mg, H))
        d2b[s] = b * V.DS2h_unit(Rk)
    for bl, bb in [('bST', 1.0), ('b0', 0.0)]:
        for fs in (1.0, 1.3):
            fv = fsat_vec(R * MPC, fs)
            for m, d1 in (('S', dS), ('L', dL)):
                res[('D3', bl, fs, m)] = chi2(fv * (d1 + bb * d2b), esd, C)
                res[('D3', bl, fs, m, '1h')] = chi2(fv * d1 + bb * d2b, esd, C)
    return res


def printA(res, out=print, suffix=()):
    for lab in ('D1', 'D2', 'D3'):
        for bl in ('bST', 'b0'):
            g = lambda fs, m: res[(lab, bl, fs, m) + suffix]
            out(f"  {lab} {bl:3s} | S(1)={g(1.0,'S'):8.2f} L(1)={g(1.0,'L'):8.2f} S(1,3)={g(1.3,'S'):8.2f} L(1,3)={g(1.3,'L'):8.2f}"
                f" | S1-L1={g(1.0,'S')-g(1.0,'L'):+8.2f} S13-L1={g(1.3,'S')-g(1.0,'L'):+8.2f} S13-L13={g(1.3,'S')-g(1.3,'L'):+8.2f}")


# ======================================================== partie B
def eps_of_M(M200, z=0.0, Gam=1.5, rhoc_halo=vb.RHOC0):
    c = 10**vb.logc_DM(M200)
    H = vb.NFW(M200, c, rhoc_halo)
    Mb = 1.3 * vb.moster_Ms(M200)
    Rsp = Rsp_of(H, z, Gam)
    Mph = M_loi(np.array([Rsp]), Mb)[0]
    MN = H.M(np.array([Rsp]))[0]
    Mlcdm = Mb * MS + MN
    return Mph / Mlcdm - 1, MN / (M200 * MS), Rsp / H.R200


def partB(z=0.0, Gam=1.5, lo=10.5, hi=13.0):
    nu, dn = cs.ST(z)
    m = (cs.Mg >= 10**lo * (1 - 1e-9)) & (cs.Mg <= 10**hi * (1 + 1e-9))
    lnM = cs.lnMg[m]; M = cs.Mg[m]
    e = np.empty(len(M)); F = np.empty(len(M))
    for i, Mi in enumerate(M):
        e[i], F[i], _ = eps_of_M(Mi, z, Gam)
    rhom = cs.Om * cs.rhoc0
    w = dn[m] * M * MS * F
    ebar = np.trapezoid(w * e, lnM) / rhom
    wsum = np.trapezoid(w, lnM) / rhom
    return ebar, wsum, M, e, F


# ======================================================== partie C
SP = 'donnees/sparc/'


def load_sparc():
    L = {}
    with open(SP + 'SPARC_Lelli2016c.mrt') as fh:
        lines = fh.readlines()
    for ln in lines[98:]:
        p = ln.split()
        if len(p) < 18: continue
        L[p[0]] = float(p[7])
    R = {}
    for f in sorted(glob.glob(SP + 'rotmod/*_rotmod.dat')):
        nm = os.path.basename(f)[:-len('_rotmod.dat')]
        d = np.loadtxt(f, comments='#', ndmin=2)
        R[nm] = d[:, 0]
    return L, R


def partC(Gam=1.5, z=0.0):
    L, R = load_sparc()
    nin = ntot = 0; worst = []; gal_out = 0
    for nm, rr in R.items():
        Ms = 0.5 * L[nm] * 1e9
        M200 = vb.moster_M200(Ms); H = vb.NFW(M200, 10**vb.logc_DM(M200))
        Rsp = Rsp_of(H, z, Gam) / KPC
        k = (rr < Rsp).sum(); nin += k; ntot += len(rr)
        if k < len(rr): gal_out += 1
        worst.append((rr.max() / Rsp, nm, rr.max(), Rsp, np.log10(Ms), np.log10(M200)))
    worst.sort(reverse=True)
    return nin, ntot, gal_out, worst, len(R), len(L)
