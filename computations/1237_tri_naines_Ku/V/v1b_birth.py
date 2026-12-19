"""1237 / V - Q1 complement: density relative to the field-dependent birth threshold rho_birth(q) (v27 thresholds)."""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1237/V')
from lib1237 import *
from lib1229 import rho_birth
A = list(np.load('/home/claude/gkr/dossier_1237/V/v1_partA.npy', allow_pickle=True))
out = []
for a in A:
    q = a['q12'] * A0
    qe = G * a['rhoR'] * 4 / 3 * np.pi * a['R']**3 / a['R']**2
    out.append('%-9s q12/a0=%.3f rho_birth(q12)=%.3e  rho150/rho_birth=%.3g  <rho>_edge/rho_birth(q_edge)=%.3g'
               % (a['name'], a['q12'], rho_birth(q), a['rho150'] / rho_birth(q), a['rhoR'] / rho_birth(qe)))
print('\n'.join(out))
open('/home/claude/gkr/dossier_1237/V/v1b_birth_out.txt', 'w').write('\n'.join(out) + '\n')
