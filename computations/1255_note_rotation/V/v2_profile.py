"""V1255 - Q1: equilibrium profiles of cases A-D (note sections 8, 14): Newton-KKT on the discrete energy,
active set for the carrier support (density >= 0, mass fixed)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np, time
from lib1255 import *


def initial(model, Mtot, R50=550.0, W=70.0, J=None):
    U = model.U
    r = model.x * U.Lkpc
    lam = 1 / (1 + np.exp((r - R50) / W)); lam[-1] = 0
    u = np.minimum((2 / np.pi) * np.arcsin(np.sqrt(np.clip(lam, 0, 1))), 0.999)
    M = np.minimum(model.x**2 * w_law(U.yb(model.x)), Mtot)
    M = np.maximum.accumulate(M)
    ic = int(np.argmax(M >= Mtot)); M[ic:] = Mtot
    dM = np.diff(M)[:J]
    return u, dM


def diagnostics(model, u, M, Mtot):
    U = model.U
    r = model.x * U.Lkpc
    lam = lam_of_u(u)[0]
    w = M * model.xi2
    P = model.energy(u, M, parts=True)
    def cross(level):
        i = np.where((lam[:-1] >= level) & (lam[1:] < level))[0]
        if len(i) == 0: return np.nan
        i = i[0]; return r[i] + (level - lam[i]) * (r[i + 1] - r[i]) / (lam[i + 1] - lam[i])
    yb = U.yb(model.x)
    ws = w_law(yb)
    dg = (w - ws) / (yb + ws)
    sel = (r >= 5) & (r <= 180)
    j = np.argmax(np.abs(dg[sel]))
    ic = int(np.argmax(M >= Mtot * (1 - 1e-12)))
    dMc = np.diff(M)
    holes = np.sum(dMc[:ic] <= 0)
    return dict(Rc=r[ic], holes=holes, R90=cross(0.9), R50=cross(0.5), R10=cross(0.1),
                dg100=np.interp(100, r, dg), eg=np.abs(dg[sel])[j], rpk=r[sel][j], P=P, dg=dg, r=r, lam=lam)


def solve_case(case, k=1.0, zeta=None, Mtot_msun=None, grid=None, verbose=False, R50=550, kappa_on=True,
               Rmax=400.0, init=None, a=None):
    U = Units(k)
    x = make_grid(U.Lkpc) if grid is None else grid
    m = Model(case, k=k, x=x, zeta=zeta, kappa_on=kappa_on, a=a)
    if Mtot_msun is None:
        xs = 180 / U.Lkpc
        Mtot = xs**2 * w_law(U.yb(xs))[0]
    else:
        Mtot = U.mred(Mtot_msun)
    AS = ActiveSolver(m, Mtot, Rmax_kpc=Rmax)
    if init is None:
        u, dM = initial(m, Mtot, R50=R50, J=AS.J)
    else:
        u, dM = init
    u, dM, M, act, Lam, res = AS.solve(u, dM, verbose=verbose)
    return m, AS, u, M, res, Mtot


if __name__ == '__main__':
    cases = sys.argv[1:] or ['D', 'A', 'B', 'C']
    for c in cases:
        t0 = time.time()
        m, AS, u, M, res, Mtot = solve_case(c)
        D = diagnostics(m, u, M, Mtot)
        P = D['P']
        print(f"case {c}: res={res:.1e} p={P['p']:.4f} d={P['d']:.4f} b_f={P['bf']:.4f}  Rc={D['Rc']:.2f} holes={D['holes']}"
              f"  R90={D['R90']:.1f} R50={D['R50']:.2f} R10={D['R10']:.1f}  dg(100)={100*D['dg100']:+.2f}%  e_g={100*D['eg']:.2f}% at {D['rpk']:.2f}"
              f"  e={P['E']:.8f}  [{time.time()-t0:.0f}s]", flush=True)
        np.savez(f'prof_{c}.npz', x=m.x, u=u, M=M, Mtot=Mtot)
