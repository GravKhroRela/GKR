"""Grid convergence check for V_min (one case) and hysteresis-free remark."""
import numpy as np, q2
from common import *
n = NFW(1e15); R = 0.5 * n.R200; rc = 3.0
for N in [2000, 4000, 8000]:
    f = lambda V: q2.lowest_eig(V, rc, q2.jacobi(V, rc, n, R)[0], FC * n.rho(R), 12.6, False, N=N)
    print(N, round(q2.bisect(f, 20, 80, 1e-4), 3))
