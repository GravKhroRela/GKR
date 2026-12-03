"""V-843 : bord conservatif R_G (M_ph(R_G) = M_b + M_c(<R_G)). Ecrit par V, aucun E/ lu.
Reutilise v838 (projection, 2-halo, ST), vbase, v837cos (copies de mes V 838/839)."""
import sys
sys.path.insert(0, 'calculs/843_bord_gauss/V')
import glob, os
import numpy as np
from scipy.optimize import brentq
import vbase as vb
import v838 as V
from v838 import G, MS, MPC, load_rar, load_fig3, chi2, halo, M_loi, Mfun, DSigma, b_ST

KPC = 3.0857e19


def halo_Ms(Ms):
    M200 = vb.moster_M200(Ms)
    return vb.NFW(M200, 10**vb.logc_DM(M200))


def crossings(Mb, H, rmin_kpc=1e-3, rmax_kpc=1e5, n=4000):
    """zeros de D(r) = M_ph(r) - M_b - M_c(<r) ; renvoie liste (r [m], signe apres)"""
    r = np.geomspace(rmin_kpc, rmax_kpc, n) * KPC
    D = M_loi(r, Mb) - Mb * MS - H.M(r)
    out = []
    for i in np.where(np.sign(D[:-1]) != np.sign(D[1:]))[0]:
        f = lambda x: M_loi(np.array([x]), Mb)[0] - Mb * MS - H.M(np.array([x]))[0]
        x = brentq(f, r[i], r[i + 1], rtol=1e-12)
        out.append((x, int(np.sign(D[i + 1]))))
    return out, r, D


LECTURE = 'ext'   # 'ext' : dernier passage montant (au-dela, M_ph > M_reelle partout) ; 'int' : premier zero depuis le centre


def R_G(Mb, H, lecture=None):
    """bord conservatif. renvoie (R_G [m] ou nan si pas de bord, info)"""
    lecture = lecture or LECTURE
    cr, r, D = crossings(Mb, H)
    info = dict(cr=cr, sign_in=int(np.sign(D[0])), sign_out=int(np.sign(D[-1])))
    if not cr:
        return np.nan, info
    if lecture == 'int':
        return cr[0][0], info
    up = [x for x, s in cr if s > 0]
    return (up[-1] if up else np.nan), info


def Mfun_G(Mb, H, RG):
    def f(r):
        r = np.asarray(r, float)
        return np.where(r <= RG, M_loi(r, Mb), Mb * MS + H.M(r))
    return f


def fsat_vec(Rphys_m, fs):
    return np.where(Rphys_m > 0.3 * MPC, fs, 1.0)


# ======================================================== partie B
def partB(out=print, dlm=0.0):
    res = {}
    for stem, lab in [('Fig-4-C1_RAR-GAMA-isolated', 'D1'), ('Fig-4-5-C1_RAR-KiDS-isolated', 'D2')]:
        if dlm != 0.0 and lab == 'D2':
            continue
        x, esd, C = load_rar(stem)
        Mg = 10**(10.69 + dlm); H = halo(Mg); b, nu = b_ST(H.M200)
        R = np.sqrt(G * Mg * MS / x)
        RG, info = R_G(Mg, H)
        out(f"{lab} logMgal={10.69+dlm:.2f}: R200 = {H.R200/KPC:.1f} kpc, R_G = {RG/KPC:.1f} kpc (R_G/R200 = {RG/H.R200:.4f}), b_ST = {b:.4f}; "
            f"pts > R_G : {(R > RG).sum()}/{len(R)}")
        dG = DSigma(R, Mfun_G(Mg, H, RG), RG)
        dL = DSigma(R, Mfun('L', Mg, H))
        dA = DSigma(R, Mfun('Lam', Mg, H))
        d2 = V.DS2h_unit(R)
        sels = [('entier', None)]
        if lab == 'D2': sels.append(('R<=0,3', x >= 7.56e-14))
        for sl, sel in sels:
            for bl, bb in [('bST', b), ('b0', 0.0)]:
                for fs in (1.0, 1.3):
                    fv = fsat_vec(R, fs)
                    for m, d1 in (('G', dG), ('L', dL), ('Lam', dA)):
                        res[(lab, sl, bl, fs, m)] = chi2(fv * (d1 + bb * d2), esd, C, sel)
                        res[(lab, sl, bl, fs, m, '1h')] = chi2(fv * d1 + bb * d2, esd, C, sel)
    if dlm != 0.0:
        return res
    R, esd, C, tr = load_fig3()
    dG = np.empty(len(R)); dL = np.empty(len(R)); dA = np.empty(len(R)); d2b = np.empty(len(R))
    for k, lm in enumerate([9.4, 10.45, 10.7, 10.9]):
        s = tr == k; Mg = 1.3 * 10**lm; H = halo(Mg); b, nu = b_ST(H.M200)
        Rk = R[s] * MPC; RG, info = R_G(Mg, H)
        out(f"D3 tranche {k+1} (logM*={lm}): R200 = {H.R200/KPC:.1f} kpc, R_G = {RG/KPC:.1f} kpc (R_G/R200 = {RG/H.R200:.4f}), "
            f"b_ST = {b:.4f}; pts > R_G : {(Rk > RG).sum()}/{s.sum()}")
        dG[s] = DSigma(Rk, Mfun_G(Mg, H, RG), RG)
        dL[s] = DSigma(Rk, Mfun('L', Mg, H))
        dA[s] = DSigma(Rk, Mfun('Lam', Mg, H))
        d2b[s] = b * V.DS2h_unit(Rk)
    for sl, sel in [('entier', None), ('R<=0,3', R <= 0.3)]:
        for bl, bb in [('bST', 1.0), ('b0', 0.0)]:
            for fs in (1.0, 1.3):
                fv = fsat_vec(R * MPC, fs)
                for m, d1 in (('G', dG), ('L', dL), ('Lam', dA)):
                    res[('D3', sl, bl, fs, m)] = chi2(fv * (d1 + bb * d2b), esd, C, sel)
                    res[('D3', sl, bl, fs, m, '1h')] = chi2(fv * d1 + bb * d2b, esd, C, sel)
    return res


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
    D = {}
    for f in sorted(glob.glob(SP + 'rotmod/*_rotmod.dat')):
        nm = os.path.basename(f)[:-len('_rotmod.dat')]
        D[nm] = np.loadtxt(f, comments='#', ndmin=2)
    return L, D


def vb2(d, Yd=0.5, Yb=0.7):
    return d[:, 3] * np.abs(d[:, 3]) + Yd * d[:, 4] * np.abs(d[:, 4]) + Yb * d[:, 5] * np.abs(d[:, 5])


def partC(mode='dernier'):
    """mode 'dernier' : M_b au dernier point ; 'max' : max_r V_bar^2 r / G (variante)"""
    L, D = load_sparc()
    nin = ntot = 0; gal_out = 0; rows = []; nobord = []; nob_pts = 0
    for nm, d in D.items():
        r = d[:, 0]; v2 = vb2(d) * 1e6
        Mbr = v2 * r * KPC / G / MS
        Mb = Mbr[-1] if mode == 'dernier' else Mbr.max()
        Ms = 0.5 * L[nm] * 1e9
        H = halo_Ms(Ms)
        if Mb <= 0:
            RG = np.nan; info = dict(cr=[], sign_in=0, sign_out=0)
        else:
            RG, info = R_G(Mb, H)
        if np.isnan(RG):
            nobord.append((nm, Mb, info['sign_in'], info['sign_out'], len(info['cr'])))
            k = len(r)   # pas de bord : tout le domaine est souple (lu comme "a l'interieur")
        else:
            k = int((r * KPC <= RG).sum())
        nin += k; ntot += len(r)
        if np.isnan(RG): nob_pts += len(r)
        if k < len(r): gal_out += 1
        rows.append((r.max() * KPC / RG if not np.isnan(RG) else 0.0, nm, r.max(), RG / KPC, np.log10(max(Mb, 1)),
                     np.log10(Ms), np.log10(H.M200), RG / H.R200, len(r) - k, len(r)))
    rows.sort(reverse=True)
    return nin, ntot, gal_out, rows, nobord, len(D), nob_pts
