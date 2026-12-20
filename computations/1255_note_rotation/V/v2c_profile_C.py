"""V1255 - case C with an initial carrier profile already truncated near the note's R_c (law x f)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np, time
from lib1255 import *
from v2_profile import solve_case, diagnostics, initial
U = Units(1)
x = make_grid(U.Lkpc, edge=(120, 200))
for fac in (1.3, 1.25):
    m0 = Model('C', x=x)
    xs = 180 / U.Lkpc; Mtot = xs**2 * w_law(U.yb(xs))[0]
    AS0 = ActiveSolver(m0, Mtot)
    u, dM = initial(m0, Mtot, R50=500, J=AS0.J)
    M = np.minimum(fac * x**2 * w_law(U.yb(x)), Mtot); M = np.maximum.accumulate(M); M[np.argmax(M >= Mtot):] = Mtot
    dM = np.diff(M)[:AS0.J]
    t0 = time.time()
    m, AS, u, M, res, Mtot = solve_case('C', grid=x, init=(u, dM))
    D = diagnostics(m, u, M, Mtot); P = D['P']
    print(f"case C (fac {fac}): res={res:.1e} p={P['p']:.4f} d={P['d']:.4f} b_f={P['bf']:.4f}  Rc={D['Rc']:.2f} holes={D['holes']}"
          f"  R90={D['R90']:.1f} R50={D['R50']:.2f} R10={D['R10']:.1f}  dg(100)={100*D['dg100']:+.2f}%  e_g={100*D['eg']:.2f}% at {D['rpk']:.2f}"
          f"  e={P['E']:.8f}  [{time.time()-t0:.0f}s]", flush=True)
    if res < 1e-9:
        np.savez('prof_C.npz', x=m.x, u=u, M=M, Mtot=Mtot); break
