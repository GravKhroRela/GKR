"""V1255 - Q2: K_u in the data window (1247): k = 0.125, 0.3, 0.42 (and 1, 2, 4 for the trend), case D,
(a) zeta fixed at 0.16 ; (b) eta fixed (zeta = 0.16/k, since chi a c^2 = 4 K_u / pi^2).
Profile, radial inertia (local / full), R for the note's displacement written in kpc, min H_1, growth time."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np, time
from lib1255 import *
from v2_profile import solve_case, diagnostics
from v3_radial import radial
import lib_dipole as LD

ks = [float(a) for a in sys.argv[2:]] or [0.125, 0.3, 0.42, 1.0, 2.0, 4.0]
variant = sys.argv[1] if len(sys.argv) > 1 else 'zeta'
for k in ks:
    t0 = time.time()
    U = Units(k)
    zeta = 0.16 if variant == 'zeta' else 0.16 / k
    x = make_grid(U.Lkpc, edge=(120, 200))
    best = None
    for R50 in (550, 450, 650, 350, 800):
        try:
            m, AS, u, M, res, Mtot = solve_case('D', k=k, zeta=zeta, grid=x, R50=R50)
        except Exception as e:
            continue
        if res < 1e-9:
            best = (m, u, M, Mtot, res); break
    if best is None:
        print(f'k={k}: no convergence (res={res:.1e})', flush=True); continue
    m, u, M, Mtot, res = best
    D = diagnostics(m, u, M, Mtot); P = D['P']
    fn = f'prof_D_k{k}_{variant}.npz'
    np.savez(fn, x=m.x, u=u, M=M, Mtot=Mtot)
    R = radial('D', fn=fn, k=k, zeta=zeta)
    Lk = U.Lkpc
    xi = lambda xx: LD.xi_note(xx * Lk / 348.955)
    dxi = lambda xx: LD.dxi_note(xx * Lk / 348.955) * Lk / 348.955
    Pr = LD.Profile(m, u, M, Mtot)
    A = Pr.R_analytic(xi=xi, dxi=dxi, xmax=6.0 * 348.955 / Lk)
    h1, ev, s, vec = Pr.growth()
    tg = U.L / (C_LIGHT * s) / MYR if np.isfinite(s) else np.nan
    print(f"k={k} ({variant}, zeta={zeta:.4f}, L={Lk:.1f} kpc): p={P['p']:.4f} d={P['d']:.4f} Rc={D['Rc']:.2f} R90={D['R90']:.1f} R50={D['R50']:.1f} R10={D['R10']:.1f}"
          f" e_g={100*D['eg']:.2f}% | radial neg local/full={R['neg_loc']}/{R['neg_full']} ratio={R['ratio']:.3f}"
          f" | R={A['R']:+.5f} (grad {A['grad']:+.4f}, field {A['field']:+.4f}) | minH1={h1:+.5f} [1/L^2] = {h1/Lk**2*1e4:+.4f} e-4/kpc^2, growth {tg:.2f} Myr [{time.time()-t0:.0f}s]", flush=True)
