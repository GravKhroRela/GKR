"""V1255 - Q1: radial stability (note section 15): local Hessian (alpha, P frozen) vs full Hessian (rank-one update),
restricted to free radial variables (u at all nodes but the box edge, active carrier cells at fixed total mass).
Also: closed form of F_s and the scaling identity check."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from lib1255 import *


def radial(case, fn=None, k=1.0, zeta=None):
    d = np.load(fn or f'prof_{case}.npz')
    x, u, M, Mtot = d['x'], d['u'], d['M'], float(d['Mtot'])
    m = Model(case, k=k, x=x, zeta=zeta)
    AS = ActiveSolver(m, Mtot)
    N = m.N
    dM = np.diff(M)[:AS.J]
    S = np.where(dM > 0)[0]
    Huu, Huc, Hcc, P = AS.system(u, M)       # full (with rank one)
    ghu, ghM, gfu, gfM = m.grads_I(u, M)
    vu = ghu[:-1] - P['bf'] * gfu[:-1]; vc = AS.T.T @ (ghM[1:] - P['bf'] * gfM[1:])
    c = 2 * m.zeta / P['If']
    # tangent basis for sum(dM_S) = 0
    nS = len(S)
    Z = np.zeros((nS, nS - 1)); Z[:-1, :] = np.eye(nS - 1); Z[-1, :] = -1
    def assemble(Huu, Huc, Hcc):
        Hs = np.zeros((N + nS - 1, N + nS - 1))
        Hs[:N, :N] = Huu; Hs[:N, N:] = Huc[:, S] @ Z; Hs[N:, :N] = Hs[:N, N:].T
        Hs[N:, N:] = Z.T @ Hcc[np.ix_(S, S)] @ Z
        return Hs
    Hf = assemble(Huu, Huc, Hcc)
    Hl = assemble(Huu - c * np.outer(vu, vu), Huc - c * np.outer(vu, vc), Hcc - c * np.outer(vc, vc))
    vs = np.concatenate([vu, Z.T @ vc[S]])
    # metric: physical weights (u: dual volume ; mass: plain) to get scale-free inertia only
    ef = np.linalg.eigvalsh(Hf); el = np.linalg.eigvalsh(Hl)
    ratio = 1 + c * vs @ np.linalg.solve(Hl, vs)
    sgn_f, ld_f = np.linalg.slogdet(Hf); sgn_l, ld_l = np.linalg.slogdet(Hl)
    return dict(neg_loc=int(np.sum(el < 0)), neg_full=int(np.sum(ef < 0)), ratio=ratio,
                ratio_det=sgn_f * sgn_l * np.exp(ld_f - ld_l), minl=el[:3], minf=ef[:3], P=P, nS=nS)


if __name__ == '__main__':
    for c in sys.argv[1:] or ['D', 'A', 'B']:
        R = radial(c)
        print(f"case {c}: free vars u:{len(np.load(f'prof_{c}.npz')['x'])-1} cells:{R['nS']}-1 ; negative modes local={R['neg_loc']} full={R['neg_full']}"
              f" ; det ratio full/local = {R['ratio']:.4f} (slogdet {R['ratio_det']:.4f}) ; lowest local {R['minl'][:2]} lowest full {R['minf'][:2]}", flush=True)
    # F_s closed form
    w = np.linspace(0.01, 0.99, 7); z = np.sqrt(1 - w)
    Fs = 18 * v(w) - 14 * w * vp(w) + 4 * w**2 * vpp(w)
    Fc = 2 * (1 - z)**4 * (z**3 + 4 * z**2 + 8 * z + 2) / z**3
    print('F_s closed form max rel diff:', np.max(np.abs(Fs / Fc - 1)), ' min F_s >0:', Fs.min() > 0)
