import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from model import Host, Sat, q_of_gb, Vp, A0, G
h = Host()
print('c', h.c, 'r200', h.r200, 'rs', h.rs, 'Re_seed', h.Re)
for r in [1, 5, 20, 50, 100, 200]:
    print(r, 'Mtot %.3e' % h.Mtot(r), 'vc %.0f' % h.vc(r), 'sig_c %.0f' % np.sqrt(h.interp(h.sig2_c, r)),
          'sig_s %.0f' % np.sqrt(h.interp(h.sig2_s, r)), 'slope %.2f' % h.interp(h.slope, r))
g = np.logspace(-3, 5, 9); q = q_of_gb(g); print('Vp(q)/gb-1 max', np.max(abs(Vp(q) / g - 1)))
print('q lims', q[0] / np.sqrt(A0 * g[0]), q[-1] / A0)
for M in [2e11, 7.5e10, 2.5e10]:
    s = Sat(M)
    for r in [1, 10, 20, 50]:
        i = np.argmin(abs(np.log(s.__class__.__init__ and np.log(r)) - 0)) if False else None
    from model import RT
    vals = [(r, np.interp(r, RT, s.Mchg) / np.interp(r, RT, s.Mst)) for r in [1, 10, 20, 50]]
    # Jacobi at R = 80, 200
    rj = []
    for R in [20, 80, 200]:
        lk = np.log(h.Mtot(R) * (3 - h.interp(h.slope, R)) / R ** 3)
        r = s.rJ(np.array([lk]))[0]
        rj.append((R, round(r, 1), round(np.interp(r, RT, s.Mst) / M, 2), '%.2e' % np.interp(r, RT, s.m)))
    print('%.1e Re=%.2f' % (M, s.Re), 'Mch/M*:', [(r, round(v, 2)) for r, v in vals], 'rJ:', rj)
