"""V1261 - Q3 : profils auto-coherents du cas D avec le terme de paroi c B g(lam) w^2 ; filtres et dipole."""
import sys, time; sys.path.insert(0, "/home/claude/gkr/dossier_1261/V"); sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
from lib1261 import *
import lib_fp as FP
from v2_profile import diagnostics


def w_drift_S(lam, rhs, c2g):
    w = FP.w_law(np.maximum(rhs, 1e-14) / np.maximum(lam, 1e-6))
    for _ in range(80):
        f = lam * vp(w) - (1 - lam)**2 * w + c2g * w - rhs
        fp = lam * vpp(w) - (1 - lam)**2 + c2g
        w = np.clip(w - f / np.where(fp > 1e-12, fp, 1e-12), 1e-14, 0.99)
    return w


def carriers_S(model, u, Mtot, d):
    U = model.U; x = model.x
    lam, lu, _ = lam_of_u(u)
    lx = lu * np.gradient(u, x)
    rhs = U.yb(x) - (U.A / U.B) * (1 - d * model.hl(lam)) * lx
    w = w_drift_S(lam, rhs, 2 * model.cS * model.g(lam))
    M = np.maximum.accumulate(x**2 * w)
    ic = int(np.argmax(M >= Mtot)) if np.any(M >= Mtot) else len(M) - 1
    M[ic:] = Mtot
    return M


def fixed_point_S(model, u, Mtot, nit=80, relax=0.5):
    d = 0.88
    M = carriers_S(model, u, Mtot, d)
    for it in range(nit):
        u = FP.u_newton(model, u, M, Mtot)
        P = model.energy(u, M, parts=True); d = P['d']
        Mn = carriers_S(model, u, Mtot, d)
        dmax = np.max(np.abs(Mn - M)) / Mtot
        M = relax * Mn + (1 - relax) * M
        if dmax < 1e-7:
            break
    return u, M, dmax


if __name__ == '__main__':
    gname = sys.argv[1] if len(sys.argv) > 1 else 'wall'
    cs = [float(c) for c in sys.argv[2:]] or [0.0, 0.5, 1.0, 2.0]
    d0 = np.load('/home/claude/gkr/dossier_1255/V/prof_D.npz'); Mtot = float(d0['Mtot'])
    u = d0['u'].copy()
    for c in cs:
        t0 = time.time()
        m = ModelS('D', x=d0['x'], cS=c, gname=gname); U = m.U
        u, M, dm = fixed_point_S(m, u, Mtot)
        gu = m.grad(u, M)[0][:-1]
        D = diagnostics(m, u, M, Mtot); P = D['P']
        Pr = LD.Profile(m, u, M, Mtot)
        R = Pr.R_analytic()['R'] + R_extra(Pr, c, gname)
        ev = H1_min(Pr, c, gname)[0]
        np.savez(f'prof_D_{gname}_c{c}.npz', x=m.x, u=u, M=M, Mtot=Mtot)
        print(f"g={gname} c={c}: |g_u|={np.max(abs(gu)):.1e} dM={dm:.1e} p={P['p']:.4f} d={P['d']:.4f} Rc={D['Rc']:.1f} R90={D['R90']:.0f} "
              f"R50={D['R50']:.1f} R10={D['R10']:.0f} ecart loi 5-180 = {100*D['eg']:.2f}% ; E_s={P['Es']:.4e} ; "
              f"R = {R:+.4f} ; min H1 = {ev[0]:+.4f} (suivant {ev[1]:+.4f}) [{time.time()-t0:.0f}s]", flush=True)
