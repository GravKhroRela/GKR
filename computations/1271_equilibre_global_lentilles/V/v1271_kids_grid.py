# v1271_kids_grid.py -- grille de profils d'equilibre (f=1, R=r_ta) en (log Mb, e) -> Delta Sigma aux rayons KiDS
# usage : definir v_logMbs (liste), v_mc2, v_tag avant exec.
import sys, time, importlib
import numpy as np
v_dir = '/home/claude/dossiers/1271_equilibre_global_lentilles/V/'
sys.path.insert(0, v_dir)
import v1271_core as C; importlib.reload(C)
import v1271_lens as LN; importlib.reload(LN)
from scipy.optimize import brentq

v_N = globals().get('v_N', 2048)
v_EG = globals().get('v_EG', [0.003, 0.01, 0.02, 0.035, 0.05, 0.075, 0.1, 0.14, 0.18])
K = LN.v_load_kids()
Rpc = K['R'] * 1e6
v_log = open(v_dir + 'v1271_kids_grid_%s_out.txt' % v_tag, 'w')
def pr(s):
    print(s); v_log.write(s + '\n'); v_log.flush()
DS = np.full((len(v_logMbs), len(v_EG) + 1, len(Rpc)), np.nan)
INFO = np.full((len(v_logMbs), len(v_EG) + 1, 4), np.nan)   # t, rf, Mc/M, Vf
for i, lm in enumerate(v_logMbs):
    t0 = time.time()
    Vf = (C.v_G * 10 ** lm * C.v_Msun * C.v_a0) ** 0.25 / 1e3
    P = C.v_params(Vf, v_mc2, R_ta=True)
    M = C.v_Malg(P)
    B = C.v_Branch(P, v_N, M)
    Em = B.emin()
    oc = dict(d=np.diff(B.cold['m']) / B.G['dV'])
    DS[i, 0] = LN.v_dsig_model(oc, P, B.G, Rpc)
    INFO[i, 0] = [0, P['R_kpc'], 1, Vf]
    ef = lambda t: (B.E(t) - Em) / M
    tlo = 2e-3
    for j, e in enumerate(v_EG):
        try:
            t = np.exp(brentq(lambda lt: ef(np.exp(lt)) - e, np.log(tlo), np.log(5.0), xtol=1e-9, rtol=1e-9))
        except ValueError as ex:
            pr('  logMb=%.2f e=%.3f echec %s' % (lm, e, ex)); continue
        o = B.sol(t); dg = C.v_diag(o, P, B.G)
        DS[i, j + 1] = LN.v_dsig_model(o, P, B.G, Rpc)
        INFO[i, j + 1] = [t, dg['rf_kpc'], dg['Mc_over_M'], Vf]
    pr('logMb=%.2f Vf=%.1f R=r_ta=%.0f kpc M=%.2f Mb : rf(e)=%s  [%.0f s]' %
       (lm, Vf, P['R_kpc'], M, ' '.join('%.0f' % x for x in INFO[i, 1:, 1]), time.time() - t0))
    np.savez(v_dir + 'v1271_kids_grid_%s.npz' % v_tag, logMb=np.array(v_logMbs), e=np.array([0.0] + list(v_EG)),
             DS=DS, INFO=INFO, Rpc=Rpc, mc2=v_mc2)
v_log.close()
