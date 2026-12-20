"""V1255 - Q3: larger carrier stock (x1.2 ... x3.3, 1254), case D, k=1, zeta=0.16: continuation in the stock.
Profile, edge, pressure, radial inertia, R (note's displacement shifted beyond R_c), min H_1, and V_c/V_law at 300 kpc, 0.5, 1 Mpc."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np, time
from lib1255 import *
from v2_profile import solve_case, diagnostics
from v3_radial import radial
import lib_dipole as LD

U = Units(1.0)
r = np.unique(np.concatenate([np.arange(0, 1200, 1.0), np.geomspace(1200, 4000, 250)]))
x = r / U.Lkpc
xs = 180 / U.Lkpc; M0 = xs**2 * w_law(U.yb(xs))[0]
facs = [float(a) for a in sys.argv[1:]] or [1.0, 1.2, 1.5, 2.0, 2.6, 3.3]
init = None
def vlaw(rk):
    y = U.yb(rk / U.Lkpc); w = w_law(y)[0]
    return np.sqrt((y + w) * A0 * rk * KPC) / 1e3
for fac in facs:
    t0 = time.time()
    Msun = U.msun(M0) * fac
    if init is not None:
        u_prev, M_prev, fprev = init
        J = int(np.searchsorted(r, 1100.0))
        Mt = U.mred(Msun)
        Mi = np.minimum(x**2 * w_law(U.yb(x)), Mt); Mi = np.maximum.accumulate(Mi); Mi[np.argmax(Mi >= Mt):] = Mt
        dM = np.diff(Mi)[:J]
        ini = (u_prev, dM)
    else:
        ini = None
    m, AS, u, M, res, Mtot = solve_case('D', grid=x, Mtot_msun=Msun, Rmax=1100.0, init=ini, R50=550 * fac**(1 / 3))
    if res > 1e-9:
        print(f'stock x{fac}: no convergence res={res:.1e} kkt={AS.kkt_phys/1e6:.2f} km2/s2', flush=True); continue
    init = (u, M, fac)
    D = diagnostics(m, u, M, Mtot); P = D['P']
    fn = f'prof_D_stock{fac}.npz'; np.savez(fn, x=m.x, u=u, M=M, Mtot=Mtot)
    lam = D['lam']
    lamc = np.interp(D['Rc'], r, lam)
    # law deviation over 5 .. min(Rc,180) and 5..Rc
    sel = (r >= 5) & (r <= D['Rc'])
    eg_all = np.max(np.abs(D['dg'][sel]))
    Mtot_kg = (Msun + 6e10) * MSUN
    Vk = lambda rk: np.sqrt(G * Mtot_kg / (rk * KPC)) / 1e3
    def vc(rk):
        Mi = np.interp(rk, r, M) * A0 * U.L**2 / G + MB * (rk**3 / (rk**2 + RB_KPC**2)**1.5)
        return np.sqrt(G * Mi / (rk * KPC)) / 1e3
    Rr = radial('D', fn=fn)
    # displacement starting just beyond the carriers
    x0 = (D['Rc'] + 9.0) / U.Lkpc
    xi = lambda xx: LD.xi_note(xx, x0=x0, x1=max(4.0, x0 + 3.0))
    dxi = lambda xx: LD.dxi_note(xx, x0=x0, x1=max(4.0, x0 + 3.0))
    Pr = LD.Profile(m, u, M, Mtot)
    A = Pr.R_analytic(xi=xi, dxi=dxi, xmax=x0 + 5)
    h1, ev, s, vec = Pr.growth()
    print(f"stock x{fac} ({Msun:.3e} Msun): p={P['p']:.4f} d={P['d']:.4f} Rc={D['Rc']:.1f} lam(Rc)={lamc:.3f} R90={D['R90']:.1f} R50={D['R50']:.1f} R10={D['R10']:.1f}"
          f" | e_g(5-180)={100*D['eg']:.2f}% e_g(5-Rc)={100*eg_all:.1f}% | Vc/Vlaw: 300kpc {vc(300)/vlaw(300):.3f}, 500kpc {vc(500)/vlaw(500):.3f}, 1Mpc {vc(1000)/vlaw(1000):.3f}"
          f" | radial neg loc/full={Rr['neg_loc']}/{Rr['neg_full']} ratio={Rr['ratio']:.3f} | R={A['R']:+.4f} (grad {A['grad']:+.4f} field {A['field']:+.4f}) minH1={h1:+.4f}"
          f" growth {U.L/(C_LIGHT*s)/MYR:.2f} Myr [{time.time()-t0:.0f}s]", flush=True)
