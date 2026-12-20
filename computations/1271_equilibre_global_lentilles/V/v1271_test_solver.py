# v1271_test_solver.py -- test de convergence du solveur emboite de V
import sys, time, importlib
import numpy as np
sys.path.insert(0, '/home/claude/dossiers/1271_equilibre_global_lentilles/V/')
import v1271_core as v_C; importlib.reload(v_C)
v_f = open('/home/claude/dossiers/1271_equilibre_global_lentilles/V/v1271_test_solver_out.txt', 'w')
def pr(s):
    print(s); v_f.write(s + '\n'); v_f.flush()
v_P = v_C.v_params(200.0, 3.0, R_kpc=1000.0)
for v_N in (2048, 8192):
    for v_t in (0.177, 0.05, 1e-3, 4e-4, 2e-4, 1e-4, 5e-5):
        t0 = time.time()
        sols = v_C.v_solve_nested(v_P, v_N, v_t, 30.0)
        its = [s[1]['it'] for s in sols]
        o = sols[-1][1]
        pr('%d t=%g %.2fs E=%.12f its=%s dec=%.2e min d=%.3e' % (v_N, v_t, time.time() - t0, o['E'], its, o['dec'], o['d'].min()))
v_f.close()
