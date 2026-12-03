"""817-V partie E : lentilles KiDS-1000 (Brouwer+21, Fig-3, 4 tranches, 60 points, covariance complete).
Chaine de 801 : g = 4 G ESD_t / bias ; C_g = cov / bias_cov x (4G)^2 ; M_b = 1,3 M*, M* = 10^{9,4 ; 10,45 ; 10,7 ; 10,9}.
Halo : relation M200(M_b) = regression de la mediane (regression quantile 0,5, i.e. moindres ecarts absolus)
de log M200 contre log M_b,last sur les galaxies SPARC Q = 1 (ajustements de B, Ud = 0,5) ; c = c_DM(M200).
Variante : Moster (M200 = Moster^-1(M*)).
Modeles : L (loi pure, g_b ponctuel) ; GKR-0 : loi pour R < R_eq, G[M_b + M_c(<R)]/R^2 au-dela.
R_eq : balayage de tenue sur [3 R_M ; 30 R200], l_w = 100 pc, delta = 1 (R_eq = 0 si rien ne tient)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linprog
from scipy.special import gammaincc
from base817 import *

HERE = os.path.dirname(os.path.abspath(__file__))
DIR = 'donnees/donnees_astro/contenu/06_lentilles_brouwer_mistele/brouwer/'


def lad(x, y):
    """regression mediane exacte (programme lineaire) : min sum |y - a - b x|"""
    n = len(x)
    c = np.concatenate([[0, 0], np.ones(n), np.ones(n)])
    Aeq = np.hstack([np.ones((n, 1)), x[:, None], np.eye(n), -np.eye(n)])
    bnd = [(None, None), (None, None)] + [(0, None)] * (2 * n)
    r = linprog(c, A_eq=Aeq, b_eq=y, bounds=bnd, method='highs')
    return r.x[0], r.x[1]


def relation(fits, Qsel=(1,), which='Mblast'):
    F = fits
    m = np.isin(F['Q'], Qsel)
    if which == 'Mblast':
        x = np.log10(F['Mblast'][m])
    else:  # information : M_b total = 0,5 L[3.6] + 1,33 M_HI
        x = np.log10(0.5 * F['L36'][m] + 1.33 * F['MHI'][m])
    y = F['lm'][m]
    a, b = lad(x, y)
    return a, b, x, y


def p(c2, n):
    return gammaincc(n / 2.0, c2 / 2.0)


def Req_of(Mb, M200, lw=100.0, delta=1.0):
    c = 10**logc_DM(M200)
    t = tenue(lambda R: G * Mb * MSUN / R**2, lambda R: Mc_halo(R, M200, c, delta), 3 * RM(Mb), 30 * R200_of(M200), lw)
    return t, c


# ---------------- donnees ----------------
K4G = 4 * G * MSUN / PC**2                    # ESD (Msun/pc^2) -> g (m/s^2)
dat = [np.loadtxt(DIR + 'Fig-3_Lensing-rotation-curves_Massbin-%d.txt' % k) for k in range(1, 5)]
cc = np.loadtxt(DIR + 'Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt')
mins = sorted(set(cc[:, 0]))
Rb = [d[:, 0] for d in dat]


def idx(mv, r):
    off = 0
    for k, mn in enumerate(mins):
        if np.isclose(mv, mn):
            j = int(np.argmin(np.abs(np.log(Rb[k] / r)))); assert abs(np.log(Rb[k][j] / r)) < 1e-3
            return off + j
        off += len(Rb[k])
    raise KeyError(mv)


N = 60
C = np.full((N, N), np.nan); Cb = np.full((N, N), np.nan)
for row in cc:
    a = idx(row[0], row[2]); b = idx(row[1], row[3])
    C[a, b] = row[4]; Cb[a, b] = row[6]
assert not np.isnan(C).any()
R = np.concatenate(Rb) * MPC
ESD = np.concatenate([d[:, 1] for d in dat]); err = np.concatenate([d[:, 3] for d in dat]); bias = np.concatenate([d[:, 4] for d in dat])
gobs = K4G * ESD / bias
Cg = C / Cb * K4G**2
Ci = np.linalg.inv(Cg)
print(f"# K = 4G Msun/pc^2 = {K4G:.5e} ; sqrt(diag C)/error in [{(np.sqrt(np.diag(C))/err).min():.4f}, {(np.sqrt(np.diag(C))/err).max():.4f}] ; "
      f"diag(bias_cov)/bias^2 in [{(np.diag(Cb)/bias**2).min():.4f}, {(np.diag(Cb)/bias**2).max():.4f}] ; tranches (min) {mins}")


def chi2(gm):
    r = gobs - gm
    return float(r @ Ci @ r)


if __name__ == '__main__':
    F5 = dict(np.load(os.path.join(HERE, 'fits_Ud0.5.npz')))
    a, b, x, y = relation(F5)
    print(f"\n=== Relation M200(M_b) : regression mediane sur SPARC Q = 1 (N = {len(x)}) ===")
    print(f"  log M200 = {a:.4f} + {b:.4f} log M_b,last    [M_b,last de {10**x.min():.2e} a {10**x.max():.2e} Msun]")
    res = y - (a + b * x)
    print(f"  residus : mediane = {np.median(res):+.4f} ; ecart absolu median = {np.median(np.abs(res)):.3f} dex ; 16-84 % = {np.percentile(res,16):+.3f} / {np.percentile(res,84):+.3f}")
    print(f"  points au-dessus / au-dessous de la droite : {(res > 1e-9).sum()} / {(res < -1e-9).sum()}")
    for lo, hi in [(7.5, 9), (9, 10), (10, 10.5), (10.5, 11), (11, 11.8)]:
        s = (x >= lo) & (x < hi)
        if s.sum():
            print(f"    tranche log M_b [{lo};{hi}) : n = {s.sum():2d} ; mediane log M200 = {np.median(y[s]):.3f} ; droite au centre median = {a + b*np.median(x[s]):.3f}")
    ols = np.polyfit(x, y, 1)
    print(f"  (info) moindres carres : log M200 = {ols[1]:.4f} + {ols[0]:.4f} log M_b ; (info) Q = 1,2,3 : {relation(F5, (1, 2, 3))[:2]}")
    at, bt = relation(F5, (1,), 'tot')[:2]
    print(f"  (info) M_b total = 0,5 L + 1,33 M_HI : log M200 = {at:.4f} + {bt:.4f} log M_b")
    np.savez(os.path.join(HERE, 'relation_E.npz'), a=a, b=b, at=at, bt=bt)

    logMs = [9.4, 10.45, 10.7, 10.9]
    out = {}
    for hn in ('SPARC', 'Moster', 'SPARC_Mbtot'):
        gL, gK = [], []
        print(f"\n=== Halo {hn} ===")
        print(" log M*  log M_b  log M200    c    R200(kpc) eta | couvert  R1(kpc)  R_eq(kpc) | marge max  R_opt(kpc)")
        for k, lm in enumerate(logMs):
            Ms = 10**lm; Mb = 1.3 * Ms
            if hn == 'SPARC':
                M200 = 10**(a + b * np.log10(Mb))
            elif hn == 'SPARC_Mbtot':
                M200 = 10**(at + bt * np.log10(Mb))
            else:
                M200 = moster_M200(Ms)
            t, c = Req_of(Mb, M200)
            Rk = R[15 * k:15 * k + 15]
            gN = G * Mb * MSUN / Rk**2
            gl = g_law(gN)
            gout = G * (Mb * MSUN + Mc_halo(Rk, M200, c)) / Rk**2
            gk = np.where(Rk < t['R_eq'], gl, gout)
            gL.append(gl); gK.append(gk)
            print(f" {lm:6.2f}  {np.log10(Mb):6.3f}  {np.log10(M200):7.3f}  {c:6.2f}  {R200_of(M200)/KPC:8.1f} {Mb/(FB*M200):5.2f} | "
                  f"{'oui' if t['couvert'] else 'NON'}  {t['R1']/KPC if t['couvert'] else 0:8.1f}  {t['R_eq']/KPC:8.1f}{'>' if t['cap'] else ' '} | {t['marge_max']:7.3f}  {t['Ropt']/KPC:8.1f}"
                  f"   [R mesures : {Rk[0]/KPC:.0f} - {Rk[-1]/KPC:.0f} kpc ; {np.sum(Rk < t['R_eq'])} pts sous R_eq]")
        gL = np.concatenate(gL); gK = np.concatenate(gK)
        cL, cK = chi2(gL), chi2(gK)
        out[hn] = (cL, cK)
        print(f"  chi2_L = {cL:.2f} (p = {p(cL, 60):.2e}) ; chi2_GKR0 = {cK:.2f} (p = {p(cK, 60):.2e}) ; difference = {cK - cL:+.2f}"
              f" -> {'<= 10 : SATISFAIT' if cK - cL <= 10 else '> 10 : NON SATISFAIT'}")
        for k in range(4):
            s = slice(15 * k, 15 * k + 15); Cik = np.linalg.inv(Cg[s, s])
            rl = (gobs - gL)[s]; rk = (gobs - gK)[s]
            print(f"     tranche {k+1} (blocs, info) : chi2_L = {rl @ Cik @ rl:7.2f} ; chi2_GKR0 = {rk @ Cik @ rk:7.2f}")
    print(f"\nCRITERE E (halo SPARC, principal) : chi2_GKR0 - chi2_L = {out['SPARC'][1] - out['SPARC'][0]:+.2f} -> "
          f"{'SATISFAIT' if out['SPARC'][1] - out['SPARC'][0] <= 10 else 'NON SATISFAIT'}")
