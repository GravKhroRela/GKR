# v1271_q3_resol.py -- controle de resolution : chi2 KiDS direct (sans interpolation) a Mb fixes (1269),
# e = 0.05, pour N = 2048 et N = 4096
import sys, importlib, time
import numpy as np
from scipy.optimize import brentq
v_dir = '/home/claude/dossiers/1271_equilibre_global_lentilles/V/'
sys.path.insert(0, v_dir)
import v1271_core as C; importlib.reload(C)
import v1271_lens as LN; importlib.reload(LN)
K = LN.v_load_kids(); Rpc = K['R'] * 1e6
out = open(v_dir + 'v1271_q3_resol_out.txt', 'w')
def pr(s):
    print(s); out.write(s + '\n'); out.flush()
x1269 = [10.32, 10.79, 10.93, 11.12]
for e in globals().get('v_Elist', [0.05]):
    for N in (2048, 4096):
        t0 = time.time(); mods = []
        for lm in x1269:
            Vf = (C.v_G * 10 ** lm * C.v_Msun * C.v_a0) ** 0.25 / 1e3
            P = C.v_params(Vf, 3.0, R_ta=True); M = C.v_Malg(P)
            B = C.v_Branch(P, N, M); Em = B.emin()
            t = np.exp(brentq(lambda lt: (B.E(np.exp(lt)) - Em) / M - e, np.log(2e-3), np.log(2.0), xtol=1e-10))
            mods.append(LN.v_dsig_model(B.sol(t), P, B.G, Rpc))
        pr('e=%.4f N=%d : chi2 direct (Mb fixes 1269) = %.3f  [%.0f s]' % (e, N, LN.v_chi2(np.concatenate(mods), K), time.time() - t0))
out.close()
