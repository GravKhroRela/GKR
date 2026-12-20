# v1271_debug.py -- diagnostic du pas de Newton
import sys, importlib
import numpy as np
from scipy.linalg import solveh_banded
sys.path.insert(0, '/home/claude/dossiers/1271_equilibre_global_lentilles/V/')
import v1271_core as v_C; importlib.reload(v_C)
v_P = v_C.v_params(200.0, 3.0, R_kpc=1000.0)
v_G1 = v_C.v_grid(v_P, 2000)
v_x = v_G1['x']
v_m = v_C.v_init(v_P, v_G1, 30.0)
v_t = 0.05
# controle du gradient par differences finies
v_o = v_C.v_eval(v_m, v_P, v_G1, v_t)
for i in (5, 300, 1000, 1500, 1990):
    h = 1e-6 * v_m[i]
    mp_ = v_m.copy(); mp_[i] += h; mm_ = v_m.copy(); mm_[i] -= h
    fd = (v_C.v_eval(mp_, v_P, v_G1, v_t, False)['J'] - v_C.v_eval(mm_, v_P, v_G1, v_t, False)['J']) / (2 * h)
    print('grad', i, v_o['g'][i - 1], fd)
for it in range(15):
    o = v_C.v_eval(v_m, v_P, v_G1, v_t)
    ab = np.zeros((2, len(o['diag']))); ab[0, 1:] = o['off']; ab[1] = o['diag']
    st = solveh_banded(ab, -o['g'])
    dec = -np.dot(o['g'], st)
    al = 1.0; why = ''
    while al > 1e-14:
        mn = v_m.copy(); mn[1:-1] += al * st
        dd = np.diff(mn); Q = mn[1:] / v_x[1:] ** 2
        if np.any(dd <= 0):
            why = 'd<0 at x=%.3g..%.3g' % (v_x[np.where(dd <= 0)[0][0]], v_x[np.where(dd <= 0)[0][-1]])
        elif np.any(Q >= 1):
            why = 'Q>=1 at x=%.3g..%.3g' % (v_x[1:][Q >= 1][0], v_x[1:][Q >= 1][-1])
        else:
            Jn = v_C.v_eval(mn, v_P, v_G1, v_t, False)['J']
            if Jn <= o['J'] - 1e-4 * al * dec:
                break
            why = 'armijo dJ=%.3e' % (Jn - o['J'])
        al *= 0.5
    print(it, 'J=%.10f dec=%.3e al=%.3e last-reject: %s' % (o['J'], dec, al, why))
    v_m = mn
