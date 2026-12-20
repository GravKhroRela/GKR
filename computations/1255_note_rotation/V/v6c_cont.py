"""V1255 - Q2: continuation in k from a saved profile (same kpc grid). usage: v6c_cont.py file k_from variant k_target nsteps"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np, time
from lib1255 import *
from v2_profile import solve_case, diagnostics
from v3_radial import radial
import lib_dipole as LD
fn0, k0, variant, kt, nst = sys.argv[1], float(sys.argv[2]), sys.argv[3], float(sys.argv[4]), int(sys.argv[5])
d = np.load(fn0); U0 = Units(k0)
r = d['x'] * U0.Lkpc; u = d['u']; M = d['M']; Lprev = U0.L
for k in np.geomspace(k0, kt, nst + 1)[1:]:
    t0 = time.time()
    U = Units(k); zeta = 0.16 if variant == 'zeta' else 0.16 / k
    x = r / U.Lkpc
    Mk = M * (Lprev / U.L)**2
    J = int(np.searchsorted(r, 400.0))
    m, AS, u2, M2, res, Mtot = solve_case('D', k=k, zeta=zeta, grid=x, init=(u.copy(), np.diff(Mk)[:J]))
    if res > 1e-9:
        print(f'k={k:.4f}: no convergence (res={res:.1e})', flush=True); break
    u, M, Lprev = u2, M2, U.L
    D = diagnostics(m, u, M, Mtot); P = D['P']
    fn = f'prof_D_k{k:.4f}_{variant}.npz'; np.savez(fn, x=m.x, u=u, M=M, Mtot=Mtot)
    Lk = U.Lkpc
    xi = lambda xx: LD.xi_note(xx * Lk / 348.955)
    dxi = lambda xx: LD.dxi_note(xx * Lk / 348.955) * Lk / 348.955
    Pr = LD.Profile(m, u, M, Mtot)
    A = Pr.R_analytic(xi=xi, dxi=dxi, xmax=6.0 * 348.955 / Lk)
    h1, ev, s, vec = Pr.growth()
    Rr = radial('D', fn=fn, k=k, zeta=zeta)
    print(f"k={k:.4f} ({variant}, zeta={zeta:.4f}, L={Lk:.1f}): p={P['p']:.4f} d={P['d']:.4f} Rc={D['Rc']:.2f} R90={D['R90']:.1f} R50={D['R50']:.1f} R10={D['R10']:.1f}"
          f" e_g={100*D['eg']:.2f}% | radial neg loc/full={Rr['neg_loc']}/{Rr['neg_full']} ratio={Rr['ratio']:.3f} | R={A['R']:+.5f} (grad {A['grad']:+.4f}, field {A['field']:+.4f})"
          f" | minH1={h1:+.5f} growth {U.L/(C_LIGHT*s)/MYR:.2f} Myr [{time.time()-t0:.0f}s]", flush=True)
