"""1251 / V - Q2: targeted search for a held MW wall with very stiff-at-low-density EOS (gamma = -2, -3), larger s0,
finer r0 grid; Kravtsov inventory and double inventory. Same machinery as v2_mw_scan.py. A stable zero needs FJ to go
from < 0 (pushed out) to > 0 (pushed in) as R_h increases.
Run: python3 -I -B v2c_targeted.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1251/V')
from lib1251 import *
import time
OUT = '/home/claude/gkr/dossier_1251/V/v2c_targeted_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)
    open(OUT, 'w').write('\n'.join(out) + '\n')
K = 0.3 * KU
N2 = float(law_cold(np.array([360.0]), MW)[0][0])
P('# MW, k = 0.3 ; N_K = %.3e (Kravtsov, r_ex 180), N_2 = %.3e (double, r_ex 360)' % (N_MW, N2))
P('# cols: inv gamma s0 | r0 w R_h | status FJ fL | rho(r0) rho(R_h) rho(r0+w) rho_coex | r_law | V/V_law 100 150 300 | lam at 211.5 262 409')
t0 = time.time()
runs = []
for g in (-2.0, -3.0):
    for s0 in (350.0, 500.0):
        for w in (200.0, 400.0):
            for r0 in (200., 225., 250., 275., 300., 325., 350., 400.):
                runs.append(('K', N_MW, g, s0, w, r0))
for s0 in (250.0, 400.0):
    for r0 in (250., 275., 300., 325., 350., 400.):
        runs.append(('2N', N2, -2.0, s0, 400.0, r0))
for inv, N, g, s0, w, r0 in runs:
    eos = EOS(g, s0)
    res = solve_charge(MW, eos, r0, w, N, r_ref=min(r0 + w / 2, 450.0))
    if not res['ok']:
        st = 'flood' if np.all(res['sc'] > 0) else ('empty' if np.all(res['sc'] < 0) else 'nobr')
        P('%-2s %+.0f %3.0f | %4.0f %4.0f %5.0f | %s' % (inv, g, s0, r0, w, r0 + w / 2, st)); continue
    f = wall_force(MW, eos, r0, w, N, K, res=res)
    vv = np.interp([100., 150., 300.], f['r'], f['Vc'] / f['Vl'])
    ll = np.interp([211.5, 262., 409.], f['r'], f['lam'])
    P('%-2s %+.0f %3.0f | %4.0f %4.0f %5.0f | %-5s %7.3f %6.3f | %6.3g %6.3g %6.3g %5.2f | %4.0f | %.2f %.2f %.2f | %.2f %.2f %.2f'
      % (inv, g, s0, r0, w, r0 + w / 2, 'ok' if f['resolved'] else 'unres', f['FJ'], f['fL'], f['rho_in'], f['rho_h'],
         f['rho_out'], f['rho_coex'], f['r_law'], vv[0], vv[1], vv[2], ll[0], ll[1], ll[2]))
P('# done in %.0f s' % (time.time() - t0))
