"""1251 / V - Q2: Milky Way, universal barotropic EOS c_s^2 = s0^2 (rho/rho0)^(gamma-1) added to the v27 charge.
For each EOS and each trial wall (r0, w) of the 1216/1230 family, the charge is put in exact hydrostatic equilibrium
(lib1251.solve_charge: enthalpy equation with support, latent-heat force and baryons) with the labelled inventory
N_MW inside R_h, and the net inward pressure FJ (local, independent evaluation) is computed.
status: ok = solution with M(R_h) = N ; flood = even an empty law region leaves more than N inside R_h (the weightless
envelope overflows: no wall can stand at this R_h with this N) ; unres = shooting not resolved (near-cold EOS).
Run: python3 -I -B v2b_mw_scan_neg.py  (k = 0.3 ; same as v2_mw_scan.py for gamma = -3, -2 only, run in parallel)
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1251/V')
from lib1251 import *
import time
OUT = '/home/claude/gkr/dossier_1251/V/v2b_mw_scan_neg_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)
    open(OUT, 'w').write('\n'.join(out) + '\n')

K = 0.3 * KU
N = N_MW if len(sys.argv) < 2 else float(sys.argv[1]) * N_MW
P('# MW, k = 0.3 (ell = %.0f kpc), N = %.3e Msun, rho0 = rho_birth = %.0f Msun/kpc^3, PI0 units' % (ell_of_K(K), N, RHO0))
P('# cols: gamma s0 | r0 w R_h | status FJ fL(latent push of charge in wall) | rho(r0) rho(R_h) rho(r0+w) rho_coex(q_h) [rho0] | r_law(10%%) | V/V_law at 100 150 300 | rs')
t0 = time.time()
for g in (-3.0, -2.0):
    for s0 in (30.0, 60.0, 120.0, 250.0):
        eos = EOS(g, s0)
        for w in (100.0, 200.0, 400.0):
            for r0 in (100., 150., 200., 250., 300., 350., 400., 500.):
                res = solve_charge(MW, eos, r0, w, N)
                if not res['ok']:
                    st = 'flood' if np.all(res['sc'] > 0) else ('empty' if np.all(res['sc'] < 0) else 'nobr')
                    P('%+.1f %4.0f | %4.0f %4.0f %5.0f | %-6s' % (g, s0, r0, w, r0 + w / 2, st))
                    continue
                f = wall_force(MW, eos, r0, w, N, K, res=res)
                vv = np.interp([100., 150., 300.], f['r'], f['Vc'] / f['Vl'])
                st = 'ok' if f['resolved'] else 'unres'
                P('%+.1f %4.0f | %4.0f %4.0f %5.0f | %-6s %7.3f %7.3f | %8.3g %8.3g %8.3g %6.2f | %5.0f | %.2f %.2f %.2f | %4.0f'
                  % (g, s0, r0, w, r0 + w / 2, st, f['FJ'], f['fL'], f['rho_in'], f['rho_h'], f['rho_out'], f['rho_coex'],
                     f['r_law'], vv[0], vv[1], vv[2], res['rs']))
P('# done in %.0f s' % (time.time() - t0))
