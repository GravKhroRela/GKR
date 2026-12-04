"""817-V information : at the last measured point, does the fitted halo reproduce the phantom mass of the law ?
p_c(R_last)/g_D(g_b(R_last)) and g_obs/g_law at R_last (Ud = 0.5)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from base817 import *
HERE = os.path.dirname(os.path.abspath(__file__))
F = dict(np.load(os.path.join(HERE, 'fits_Ud0.5.npz')))
RES = np.load(os.path.join(HERE, 'sB_res.npy'), allow_pickle=True).item(); P = RES['P']
cov = np.array([r['covered'] for r in P])
r1, r2, r3 = [], [], []
for i, nm in enumerate(F['name']):
    d = np.loadtxt('data/sparc/rotmod/%s_rotmod.dat' % nm)
    Rl = F['Rlast'][i]; gb = F['vb2last'][i] / Rl
    dP, gD, gl = law(np.array([gb]))
    pc = G * Mnfw_enc(Rl, 10**F['lm'][i], 10**F['lc'][i]) / Rl**2
    gobs = (d[-1, 1] * 1e3)**2 / Rl
    r1.append(pc / gD[0]); r2.append(gobs / gl[0]); r3.append(dP[0] / gb / gD[0])
r1, r2, r3 = map(np.array, (r1, r2, r3)); Q = F['Q']
for lab, m in [("175", np.ones(175, bool)), ("Q = 1", Q == 1), ("covered", cov), ("not covered", ~cov)]:
    print(f"{lab:14s} : p_c/g_D at R_last : median {np.median(r1[m]):.3f} (16/84 % {np.percentile(r1[m],16):.3f}/{np.percentile(r1[m],84):.3f}) ; "
          f"g_obs/g_law : median {np.median(r2[m]):.3f} ; median threshold g_c*/g_D {np.median(r3[m]):.3f} ; fraction p_c(R_last) < g_c* :{np.mean(r1[m] < r3[m]):.2f}")
