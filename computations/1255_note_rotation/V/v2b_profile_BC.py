"""V1255 - cases B, C (and A refined) with initial guesses near the note's R50 and edge refinement near R_c."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np, time
from lib1255 import *
from v2_profile import solve_case, diagnostics
for c, R50, edge in (('A', 460, (110, 170)), ('B', 390, (120, 200)), ('C', 500, (120, 200))):
    for W in (70, 50, 100):
        t0 = time.time()
        U = Units(1)
        x = make_grid(U.Lkpc, edge=edge)
        m, AS, u, M, res, Mtot = solve_case(c, grid=x, R50=R50 + 0 * W)
        D = diagnostics(m, u, M, Mtot); P = D['P']
        print(f"case {c} (init R50={R50}): res={res:.1e} p={P['p']:.4f} d={P['d']:.4f} b_f={P['bf']:.4f}  Rc={D['Rc']:.2f} holes={D['holes']}"
              f"  R90={D['R90']:.1f} R50={D['R50']:.2f} R10={D['R10']:.1f}  dg(100)={100*D['dg100']:+.2f}%  e_g={100*D['eg']:.2f}% at {D['rpk']:.2f}"
              f"  e={P['E']:.8f}  [{time.time()-t0:.0f}s]", flush=True)
        if res < 1e-9:
            np.savez(f'prof_{c}.npz', x=m.x, u=u, M=M, Mtot=Mtot)
            break
