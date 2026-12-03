"""817-V information (hors verdict) : balayage en l_w de B, C, E, F, pour orienter une correction ciblee (non appliquee)."""
import sys, os, io, contextlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from base817 import *
from sB_tenue import run
with contextlib.redirect_stdout(io.StringIO()):
    import sC_super as C
    import sE_kids as E
    import sF_cosmo as Fc
HERE = os.path.dirname(os.path.abspath(__file__))
F5 = dict(np.load(os.path.join(HERE, 'fits_Ud0.5.npz')))
rel = np.load(os.path.join(HERE, 'relation_E.npz')); a, b = float(rel['a']), float(rel['b'])
print(" l_w(pc) | B f_cov 175 / Q=1 | C tiennent | E chi2_GKR0 - chi2_L | F Q(delta=1) ; dsigma8/sigma8")
for lw in [100, 30, 10, 3, 1, 0.5]:
    P = run(F5, lw=lw)
    cov = np.array([r['couvert'] for r in P]); Q = F5['Q']
    nC = sum(C.un(v, lw=lw)['couvert'] for v in C.rows)
    gL, gK = [], []
    for k, lm in enumerate([9.4, 10.45, 10.7, 10.9]):
        Mb = 1.3 * 10**lm; M200 = 10**(a + b * np.log10(Mb))
        t, c = E.Req_of(Mb, M200, lw=lw)
        Rk = E.R[15 * k:15 * k + 15]
        gl = g_law(G * Mb * MSUN / Rk**2)
        gK.append(np.where(Rk < t['R_eq'], gl, G * (Mb * MSUN + Mc_halo(Rk, M200, c)) / Rk**2)); gL.append(gl)
    d = E.chi2(np.concatenate(gK)) - E.chi2(np.concatenate(gL))
    q = Fc.Qint(1.0, 1, step=0.05, lw=lw)[0]
    print(f" {lw:6.1f}  | {cov.mean():.3f} / {cov[Q==1].mean():.3f} | {nC:2d}/15 | {d:+8.2f} | {q:.3e} ; {min(q,1)*0.0745:.2e}")
