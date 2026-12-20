"""1251 / V - check of the 'resolved' flag of v5: how far M(R_h) is from N for three representative unresolved cases,
and the law radius / FJ sensitivity when the inventory error is that size. Run: python3 -I -B v7_check_inventory.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1251/V')
from lib1251 import *
K = 0.3 * KU
out = []
for g, s0, r0, w in ((-3.0, 500.0, 250.0, 400.0), (0.0, 60.0, 200.0, 400.0), (-2.0, 500.0, 200.0, 400.0)):
    eos = EOS(g, s0)
    res = solve_charge_c(MW, eos, r0, w, N_MW)
    f = wall_force(MW, eos, r0, w, N_MW, K, res=res)
    out.append('gamma %+.0f s0 %.0f r0 %.0f w %.0f : M(R_h)/N = %.4f ; FJ = %.3f ; r_law = %.0f ; rs = %.1f dl = %+.4f (OLD solver, superseded)'
               % (g, s0, r0, w, f['M_Rh'] / N_MW, f['FJ'], f['r_law'], res['rs'], res['dl']))
    print(out[-1], flush=True)
open('/home/claude/gkr/dossier_1251/V/v7_check_inventory_out.txt', 'w').write('\n'.join(out) + '\n')
