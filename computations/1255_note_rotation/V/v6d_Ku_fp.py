"""V1255 - Q2 (robust): K_u scan with fixed-point initial guess + Newton-KKT. usage: v6d_Ku_fp.py variant k1 k2 ..."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np, time
from lib1255 import *
from lib_fp import fixed_point
from v2_profile import solve_case, diagnostics, initial
from v3_radial import radial
import lib_dipole as LD
variant = sys.argv[1]
r = np.unique(np.concatenate([np.arange(0, 120, 0.5), np.arange(120, 200, 0.25), np.arange(200, 1200, 1.0), np.geomspace(1200, 4000, 250)]))
u_prev = None
for k in [float(a) for a in sys.argv[2:]]:
    t0 = time.time()
    U = Units(k); zeta = 0.16 if variant == 'zeta' else 0.16 / k
    x = r / U.Lkpc
    m = Model('D', k=k, x=x, zeta=zeta)
    xs = 180 / U.Lkpc; Mt = xs**2 * w_law(U.yb(xs))[0]
    u0 = initial(m, Mt, R50=550)[0] if u_prev is None else u_prev
    u0, Mfp = fixed_point(m, u0, Mt)
    J = int(np.searchsorted(x * U.Lkpc, 400.0))
    mm, AS, u, M, res, Mtot = solve_case('D', k=k, zeta=zeta, grid=x, init=(u0, np.diff(Mfp)[:J]))
    tag = '(full)'
    if res > 1e-9:
        u, M, mm, tag = u0, Mfp, m, f'(fixed point only, KKT res {res:.1e})'
    u_prev = u
    D = diagnostics(mm, u, M, Mt); P = D['P']
    fn = f'prof_D_k{k}_{variant}.npz'; np.savez(fn, x=mm.x, u=u, M=M, Mtot=Mt)
    Lk = U.Lkpc
    xi = lambda xx: LD.xi_note(xx * Lk / 348.955)
    dxi = lambda xx: LD.dxi_note(xx * Lk / 348.955) * Lk / 348.955
    Pr = LD.Profile(mm, u, M, Mt)
    A = Pr.R_analytic(xi=xi, dxi=dxi, xmax=6.0 * 348.955 / Lk)
    h1, ev, s, vec = Pr.growth()
    Rr = radial('D', fn=fn, k=k, zeta=zeta)
    print(f"k={k} {tag} ({variant}, zeta={zeta:.4f}, L={Lk:.1f}): p={P['p']:.4f} d={P['d']:.4f} Rc={D['Rc']:.2f} R90={D['R90']:.1f} R50={D['R50']:.1f} R10={D['R10']:.1f}"
          f" e_g={100*D['eg']:.2f}% | radial neg loc/full={Rr['neg_loc']}/{Rr['neg_full']} ratio={Rr['ratio']:.3f} | R={A['R']:+.5f} (grad {A['grad']:+.4f}, field {A['field']:+.4f})"
          f" | minH1={h1:+.5f} = {h1/Lk**2*1e6:+.3f}e-6/kpc^2 growth {U.L/(C_LIGHT*s)/MYR:.2f} Myr [{time.time()-t0:.0f}s]", flush=True)
