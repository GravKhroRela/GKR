"""1251 / V - Q2 (corrects v2_mw_scan / v2c_targeted): Milky Way with a universal barotropic EOS, enthalpy kept
CONTINUOUS with the law region (lib1251.solve_charge_c: the start density at rs may differ from the cold law by at most
1 %; rs moves inward until this holds). v2/v2c allowed arbitrary density jumps at rs (shooting parameter dl up to -3.9),
which acts as an unphysical inner wall: their FJ and r_law are NOT used for conclusions.
Output per (EOS, wall): status, FJ (net inward pressure, PI0), latent push fL, density at the wall, law radius
(charge 10 % below the unlimited law), V/V_law at 50/100/150/300 kpc, resolved flag (M(R_h) = N to 0.2 %).
Run: python3 -I -B v5_mw_phys.py A   (or B ; the two halves of the family list run in parallel)
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1251/V')
from lib1251 import *
import time
part = sys.argv[1] if len(sys.argv) > 1 else 'A'
OUT = '/home/claude/gkr/dossier_1251/V/v5_mw_phys_%s_out.txt' % part
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)
    open(OUT, 'w').write('\n'.join(out) + '\n')
K = 0.3 * KU
FAM = {'A': ((0.5, 120.0), (0.0, 60.0), (0.0, 250.0), (-1.0, 120.0)),
       'B': ((-1.0, 250.0), (-2.0, 250.0), (-2.0, 500.0), (-3.0, 500.0))}[part]
WALLS = ((200., 200.), (300., 200.), (350., 200.), (200., 400.), (250., 400.), (300., 400.))
P('# MW, k = 0.3, N = %.3e ; cols: gamma s0 | r0 w R_h | status FJ fL | rho(r0) rho(R_h) rho(r0+w) rho_coex [rho0] | r_law | V/V_law 50 100 150 300 | rs dl resolved' % N_MW)
t0 = time.time()
for g, s0 in FAM:
    eos = EOS(g, s0)
    for r0, w in WALLS:
        res = solve_charge_c(MW, eos, r0, w, N_MW)
        if not res['ok']:
            P('%+.1f %3.0f | %4.0f %4.0f %5.0f | %-10s (last rs %.1f)' % (g, s0, r0, w, r0 + w / 2, res['status'], res['rs'])); continue
        f = wall_force(MW, eos, r0, w, N_MW, K, res=res)
        vv = np.interp([50., 100., 150., 300.], f['r'], f['Vc'] / f['Vl'])
        P('%+.1f %3.0f | %4.0f %4.0f %5.0f | %-5s %7.3f %6.3f | %7.3g %6.3g %6.3g %5.2f | %5.0f | %.2f %.2f %.2f %.2f | %5.1f %+.4f %s'
          % (g, s0, r0, w, r0 + w / 2, 'ok', f['FJ'], f['fL'], f['rho_in'], f['rho_h'], f['rho_out'], f['rho_coex'],
             f['r_law'], vv[0], vv[1], vv[2], vv[3], res['rs'], res['dl'], f['resolved']))
P('# done in %.0f s' % (time.time() - t0))
