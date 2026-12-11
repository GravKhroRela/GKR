"""Dossier 1127, V: extra checks -- beta of (charge + ICM gas), BCG field vs a0."""
import itertools, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from v1127 import build, MASSES, MSTARS, RES, VARIANTS
from model import mean_local_slope, A0, G
out = []
P = lambda s='': (print(s), out.append(s))
P('## beta of (charge + ICM gas), local mean slope 5-20 kpc (gas variant)')
P('| variant | rc/R500 | beta(charge+gas) mean (min-max) |')
P('|---|---|---|')
for v in VARIANTS:
    for rcf in [0.05, 0.1]:
        b = []
        for M, Ms, Re in itertools.product(MASSES, MSTARS, RES):
            halo, bcg, gas, ch, rt = build(M, Ms, Re, v, gas_mode='beta', rc_frac=rcf)
            b.append(mean_local_slope(lambda r: ch.rho(r) + gas.rho(r), 5.0, 20.0))
        P('| %s | %.2f | %.3f (%.3f-%.3f) |' % (v, rcf, np.mean(b), min(b), max(b)))
P()
P('## BCG stellar field / a0 at 5, 10, 20 kpc')
for Ms, Re in itertools.product(MSTARS, RES):
    from model import Hernquist
    b = Hernquist(Ms, Re)
    P('- M*=%.1e Re=%.0f: %s' % (Ms, Re, ', '.join('%.1f' % (G * b.M(r) / r**2 / A0) for r in [5, 10, 20])))
open('out_q3.txt', 'w').write('\n'.join(out) + '\n')
