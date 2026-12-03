"""817-V partie B (1) : ajustement NFW par galaxie des 175 courbes SPARC.
V_bar^2 = Ud Vd|Vd| + Ub Vb|Vb| + Vg|Vg| ; V^2 = V_bar^2 + V_NFW^2 ;
parametres log M200 in [8 ; 14,5], log c (borne large [-0,5 ; 2,5]) ;
minimise chi2 + ((log c - log c_DM(M200))/0,11)^2 (Dutton-Maccio, h = 0,674, 200 rho_c, H0 = 67,4).
Usage : python3 -I -B sB_fit.py Ud  -> fits_Ud<Ud>.npz"""
import sys, os, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from base817 import *

UD = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5
UB = 0.7
DIR = 'donnees/sparc/'
KMS = 1e3

# table MRT
mrt = {}
for l in open(DIR + 'SPARC_Lelli2016c.mrt').read().splitlines()[98:]:
    w = l.split()
    if len(w) < 18:
        continue
    name = w[0]
    mrt[name] = dict(L36=float(w[7]) * 1e9, MHI=float(w[13]) * 1e9, Q=int(w[17]), T=int(w[1]))

LMG = np.arange(8.0, 14.5001, 0.02)
LCG = np.arange(-0.5, 2.5001, 0.01)


def vnfw2(Rm, lm, lc):
    """V_NFW^2 (m^2/s^2) ; Rm (m) ; lm, lc tableaux diffusables"""
    M200 = 10**lm; c = 10**lc
    return G * Mnfw_enc(Rm, M200, c) / Rm


def fit(d):
    Rk, Vo, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    Rm = Rk * KPC
    vb2 = (UD * Vd * np.abs(Vd) + UB * Vb * np.abs(Vb) + Vg * np.abs(Vg)) * KMS**2

    def obj(p):
        lm, lc = p
        v2 = vb2 + vnfw2(Rm, lm, lc)
        vm = np.sqrt(np.maximum(v2, 0)) / KMS
        return np.sum(((Vo - vm) / eV)**2) + ((lc - logc_DM(10**lm)) / 0.11)**2

    # grille (vectorisee sur log c pour chaque log M200)
    best = (np.inf, None)
    for lm in LMG:
        v2 = vb2[None, :] + vnfw2(Rm[None, :], lm, LCG[:, None])
        vm = np.sqrt(np.maximum(v2, 0)) / KMS
        J = np.sum(((Vo[None, :] - vm) / eV[None, :])**2, axis=1) + ((LCG - logc_DM(10**lm)) / 0.11)**2
        k = int(np.argmin(J))
        if J[k] < best[0]:
            best = (J[k], (lm, LCG[k]))
    r = minimize(obj, best[1], method='L-BFGS-B', bounds=[(8, 14.5), (-0.5, 2.5)],
                 options=dict(ftol=1e-14, gtol=1e-10, maxiter=2000))
    p = r.x if r.fun <= best[0] else np.array(best[1])
    J = min(r.fun, best[0])
    lm, lc = p
    chi2 = J - ((lc - logc_DM(10**lm)) / 0.11)**2
    return lm, lc, chi2, J, len(Rk), vb2


if __name__ == '__main__':
    files = sorted(glob.glob(DIR + 'rotmod/*_rotmod.dat'))
    out = dict(name=[], lm=[], lc=[], chi2=[], J=[], n=[], Rlast=[], vb2last=[], Mblast=[], Q=[], L36=[], MHI=[], T=[])
    for f in files:
        name = os.path.basename(f).replace('_rotmod.dat', '')
        d = np.loadtxt(f)
        lm, lc, chi2, J, n, vb2 = fit(d)
        Rl = d[-1, 0] * KPC
        Mbl = vb2[-1] * Rl / G / MSUN
        for k, v in zip(['name', 'lm', 'lc', 'chi2', 'J', 'n', 'Rlast', 'vb2last', 'Mblast', 'Q', 'L36', 'MHI', 'T'],
                        [name, lm, lc, chi2, J, n, Rl, vb2[-1], Mbl, mrt[name]['Q'], mrt[name]['L36'], mrt[name]['MHI'], mrt[name]['T']]):
            out[k].append(v)
        print(f"{name:12s} Q={mrt[name]['Q']} n={n:3d} logM200={lm:7.3f} logc={lc:6.3f} (DM {logc_DM(10**lm):5.3f}) "
              f"chi2={chi2:9.2f} chi2/n={chi2/n:6.2f} logMb,last={np.log10(Mbl):6.3f}  {'BORNE' if (lm < 8.001 or lm > 14.499 or lc < -0.499 or lc > 2.499) else ''}")
    np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fits_Ud%.1f.npz' % UD), **{k: np.array(v) for k, v in out.items()})
    lm = np.array(out['lm'])
    print(f"# Ud = {UD} : {len(lm)} galaxies ; log M200 aux bornes : {np.sum(lm < 8.001)} (8) / {np.sum(lm > 14.499)} (14,5)")
