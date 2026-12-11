"""Depletion ratios rho_dep/rho_NFW outside the R2 wall (isotropic Eddington DF)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import v1128 as V
out = []
P = lambda s='': (print(s), out.append(s))
P('| M200 | M* | Re | r_d | ratio at 1.1 r_d | 1.5 r_d | 2 r_d | 3 r_d | 5 r_d |')
P('|---|---|---|---|---|---|---|---|---|')
for M, Ms, Re in [(1e15, 0.7e12, 20.0), (1e15, 1.5e12, 20.0), (1e15, 3e12, 20.0), (0.4e15, 3e12, 40.0), (2e15, 1.5e12, 40.0)]:
    S = V.System(M, Ms, Re)
    d = V.domain(S, 'R2')
    ed = V.Eddington(S)
    rd = d['rd']
    rat = []
    for k in (1.1, 1.5, 2, 3, 5):
        rho, rdep, _, _ = ed.moments(k * rd, rd)
        rat.append(rdep / rho)
    P('| %.1e | %.1e | %.0f | %.1f | ' % (M, Ms, Re, rd) + ' | '.join('%.2f' % x for x in rat) + ' |')
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out_dep.txt'), 'w') as fh:
    fh.write('\n'.join(out) + '\n')
