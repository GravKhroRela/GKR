"""V1255 - Q3: larger carrier stock, robust version: fixed-point initial guess (kappa = 0 carrier law with drift),
then Newton-KKT on the full discrete energy (with cohesion) and an explicit KKT check."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np, time
from lib1255 import *
from lib_fp import fixed_point
from v2_profile import solve_case, diagnostics, initial
from v3_radial import radial
import lib_dipole as LD
U = Units(1.0)
r = np.unique(np.concatenate([np.arange(0, 1200, 1.0), np.geomspace(1200, 4000, 250)]))
x = r / U.Lkpc
xs = 180 / U.Lkpc; M0 = xs**2 * w_law(U.yb(xs))[0]
def vlaw(rk):
    y = U.yb(rk / U.Lkpc); w = w_law(y)[0]
    return np.sqrt((y + w) * A0 * rk * KPC) / 1e3
u_prev = None
for fac in [float(a) for a in sys.argv[1:]]:
    t0 = time.time()
    Msun = U.msun(M0) * fac
    m = Model('D', x=x)
    Mt = U.mred(Msun)
    if u_prev is None:
        u0, _ = initial(m, Mt, R50=550 * fac**(1 / 3))
    else:
        u0 = u_prev
    u0, Mfp = fixed_point(m, u0, Mt, verbose=False)
    J = int(np.searchsorted(r, 1100.0))
    mm, AS, u, M, res, Mtot = solve_case('D', grid=x, Mtot_msun=Msun, Rmax=1100.0, init=(u0, np.diff(Mfp)[:J]))
    Dfp = diagnostics(m, u0, Mfp, Mt)
    print(f'stock x{fac}: fixed point (kappa=0 law): Rc={Dfp["Rc"]:.1f} R50={Dfp["R50"]:.1f} p={Dfp["P"]["p"]:.4f} e_g={100*Dfp["eg"]:.2f}% ;'
          f' KKT solve res={res:.1e} kkt={AS.kkt_phys/1e6:+.2f} km2/s2', flush=True)
    if res > 1e-9:
        u, M, mm = u0, Mfp, m
        tag = '(fixed point only)'
    else:
        tag = '(full)'
    u_prev = u
    D = diagnostics(mm, u, M, Mt); P = D['P']
    fn = f'prof_D_stock{fac}.npz'; np.savez(fn, x=mm.x, u=u, M=M, Mtot=Mt)
    lamc = np.interp(D['Rc'], r, D['lam'])
    sel = (r >= 5) & (r <= D['Rc'])
    eg_all = np.max(np.abs(D['dg'][sel]))
    def vc(rk):
        Mi = np.interp(rk, r, M) * A0 * U.L**2 / G + MB * (rk**3 / (rk**2 + RB_KPC**2)**1.5)
        return np.sqrt(G * Mi / (rk * KPC)) / 1e3
    Rr = radial('D', fn=fn)
    x0 = (D['Rc'] + 9.0) / U.Lkpc
    xi = lambda xx: LD.xi_note(xx, x0=x0, x1=max(4.0, x0 + 3.0))
    dxi = lambda xx: LD.dxi_note(xx, x0=x0, x1=max(4.0, x0 + 3.0))
    Pr = LD.Profile(mm, u, M, Mt)
    A = Pr.R_analytic(xi=xi, dxi=dxi, xmax=x0 + 5)
    h1, ev, s, vec = Pr.growth()
    print(f"   {tag} p={P['p']:.4f} d={P['d']:.4f} Rc={D['Rc']:.1f} lam(Rc)={lamc:.3f} R90={D['R90']:.1f} R50={D['R50']:.1f} R10={D['R10']:.1f}"
          f" | e_g(5-180)={100*D['eg']:.2f}% e_g(5-Rc)={100*eg_all:.1f}% | Vc/Vlaw: 300kpc {vc(300)/vlaw(300):.3f}, 500kpc {vc(500)/vlaw(500):.3f}, 1Mpc {vc(1000)/vlaw(1000):.3f}"
          f" | radial neg loc/full={Rr['neg_loc']}/{Rr['neg_full']} ratio={Rr['ratio']:.3f} | R={A['R']:+.4f} (grad {A['grad']:+.4f} field {A['field']:+.4f}) minH1={h1:+.4f}"
          f" growth {U.L/(C_LIGHT*s)/MYR:.2f} Myr [{time.time()-t0:.0f}s]", flush=True)
