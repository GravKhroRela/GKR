# v1271_q3_law.py -- reference : loi algebrique sans bord (baryons ponctuels), M_b libre par tranche
import sys, importlib
import numpy as np
from scipy.optimize import minimize
v_dir = '/home/claude/dossiers/1271_equilibre_global_lentilles/V/'
sys.path.insert(0, v_dir)
import v1271_core as C; importlib.reload(C)
import v1271_lens as LN; importlib.reload(LN)
out = open(v_dir + 'v1271_q3_law_out.txt', 'w')
def pr(s):
    print(s); out.write(s + '\n'); out.flush()
K = LN.v_load_kids()
Rpc = K['R'] * 1e6
pr('N donnees = %d ; rayons (Mpc) = %s' % (len(K['data']), ' '.join('%.3f' % r for r in K['R'])))
pr('controle erreurs : sqrt(diag cov)/erreur fichier : min %.3f max %.3f' % ((K['err_diag'] / K['err_file']).min(), (K['err_diag'] / K['err_file']).max()))
# test du projecteur : sphere isotherme singuliere tronquee tres loin
V = 200e3; re = np.concatenate([[0], np.geomspace(1e-1, 1e10, 6000)])
rho = (V ** 2 / (4 * np.pi * C.v_G * (0.5 * (re[1:] + re[:-1]) * LN.v_pc) ** 2)) / LN.v_RHO_UNIT
# densite moyenne exacte de coquille : M = V^2 dr / G
rho = (V ** 2 * np.diff(re) * LN.v_pc / C.v_G / C.v_Msun) / ((4 * np.pi / 3) * np.diff(re ** 3))
ds, _, _ = LN.v_dsig_shells(re, rho, Rpc)
ana = V ** 2 / (4 * C.v_G * Rpc * LN.v_pc) / C.v_Msun * LN.v_pc ** 2
pr('test SIS : DeltaSigma num/analytique : %s' % ' '.join('%.5f' % x for x in ds / ana))

def model_law(lms):
    return np.concatenate([LN.v_dsig_law_point(lm, Rpc) for lm in lms])
def chi2(lms):
    return LN.v_chi2(model_law(lms), K)
x0 = np.array([10.32, 10.79, 10.93, 11.12])
pr('chi2 loi aux log Mb du dossier 1269 (10.32,10.79,10.93,11.12) = %.2f' % chi2(x0))
r = minimize(chi2, x0, method='Nelder-Mead', options=dict(xatol=1e-5, fatol=1e-6, maxiter=4000))
pr('chi2 loi, Mb libres = %.2f a log Mb = %s' % (r.fun, ' '.join('%.3f' % v for v in r.x)))
np.savez(v_dir + 'v1271_q3_law.npz', x=r.x, chi2=r.fun, x0=x0, chi2x0=chi2(x0))
out.close()
