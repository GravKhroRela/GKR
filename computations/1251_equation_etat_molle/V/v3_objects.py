"""1251 / V - Q2/Q3: the soft EOS for smaller isolated objects (M33-like, LMC-like analogues, dwarfs), k = 0.3.
Same machinery as v5_mw_phys.py (charge enthalpy continuous with the law region, labelled inventory N inside R_h,
local wall force FJ). Trial walls r0 = (1.0, 1.5) r_ex, w = ell = 191 kpc. Reported: status, FJ, density at the wall,
law radius r_law (charge 10 % below the unlimited law) / r_ex, V/V_law at 0.5 r_ex and r_ex.
Run: python3 -I -B v3_objects.py A  (gamma = 0, s0 = 60)   or  B  (gamma = -3, s0 = 500)
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1251/V')
from lib1251 import *
import time
part = sys.argv[1] if len(sys.argv) > 1 else 'A'
OUT = '/home/claude/gkr/dossier_1251/V/v3_objects_%s_out.txt' % part
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)
    open(OUT, 'w').write('\n'.join(out) + '\n')
K = 0.3 * KU; ell = ell_of_K(K)
g, s0 = {'A': (0.0, 60.0), 'B': (-3.0, 500.0)}[part]
eos = EOS(g, s0)
P('# k = 0.3, ell = %.0f kpc, EOS gamma = %+.1f s0 = %.0f ; cols: object | r0/r_ex w R_h | status FJ fL | rho(R_h) rho_coex [rho0] | r_law/r_ex | V/V_law at 0.5 r_ex, r_ex | rs dl resolved' % (ell, g, s0))
t0 = time.time()
for name, Mb, rex in (('M33-like 8.6e9', 8.6e9, 121.0), ('LMC-like 3.2e9', 3.2e9, 107.0), ('dwarf 1e9', 1e9, 80.0), ('dwarf 1e8', 1e8, 40.0)):
    bar, N = galaxy(Mb, rex)
    for f0 in (1.0, 1.5):
        r0 = f0 * rex; w = ell
        res = solve_charge_c(bar, eos, r0, w, N, rs_min=1.0)
        if not res['ok']:
            P('%-15s | %.1f %4.0f %5.0f | %s (last rs %.1f)' % (name, f0, w, r0 + w / 2, res['status'], res['rs'])); continue
        f = wall_force(bar, eos, r0, w, N, K, res=res)
        vv = np.interp([0.5 * rex, rex], f['r'], f['Vc'] / f['Vl'])
        P('%-15s | %.1f %4.0f %5.0f | ok %7.3f %6.3f | %7.3g %5.2f | %5.2f | %.2f %.2f | %5.1f %+.4f %s'
          % (name, f0, w, r0 + w / 2, f['FJ'], f['fL'], f['rho_h'], f['rho_coex'], f['r_law'] / rex, vv[0], vv[1],
             res['rs'], res['dl'], f['resolved']))
P('# done in %.0f s' % (time.time() - t0))
