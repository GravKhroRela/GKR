"""V1260 - Q3 (variante : Omega_T nul dans le fond, -T_inf dans la matiere) : profil D re-equilibre avec piege de frequence (rampe S3 nulle sous r_a), puis dipole :
R (transport, note §17) + contribution du piege, min H_1 et taux de croissance (note §18)."""
import sys, time; sys.dont_write_bytecode = True
sys.path.insert(0, "/home/claude/gkr/dossier_1255/V"); sys.path.insert(0, "/home/claude/gkr/dossier_1260/V")
import numpy as np
from lib1255 import *
from lib1260 import TrapModel
from lib_dipole import Profile, xi_note, dxi_note, S3
sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
from v2_profile import diagnostics
d0 = np.load('/home/claude/gkr/dossier_1255/V/prof_D.npz')
x = d0['x']; Mtot = float(d0['Mtot'])
U = Units(1.0); r = x * U.Lkpc
ra = float(sys.argv[1]) if len(sys.argv) > 1 else 200.0
rb = float(sys.argv[2]) if len(sys.argv) > 2 else 900.0
amps = [float(s) for s in sys.argv[3:]] or [0.0, 0.01, 0.02, 0.04, 0.07, 0.1, 0.2]
omD = np.sqrt(1/16 * 1.214966) / U.tc

def R_trap(Pr, mo, wr, eps=2e-3, x0=0.3, x1=5.05, nx=30001, nth=64):
    xs = np.linspace(x0, x1, nx); c, wc = np.polynomial.legendre.leggauss(nth)
    X, Xp = xi_note(xs)[:, None], dxi_note(xs)[:, None]; cc = c[None, :]; xx = xs[:, None]
    f = mo.f(lam_of_u(Pr.us(xs))[0])[:, None]
    def e(ep):
        J = 1 + ep * Xp * cc
        yr = np.sqrt(xx**2 * (1 - cc**2) + (xx * cc + ep * X)**2)
        T = np.interp(yr, mo.x, mo.Tn)
        return np.trapezoid(xs**2 * ((-(wr - T)**2 * f * J) @ wc / 2), xs)
    return 3 * (e(eps) + e(-eps) - 2 * e(0)) / (Pr.R_analytic()['N'] * eps**2)

init = None
print(f"variante fond nul : T(r) = T_inf [S3(...) - 1] ; rampe S3((r-{ra:.0f})/({rb:.0f}-{ra:.0f})) ; amplitude donnee par T_inf/w_r(D)")
for amp in amps:
    t0 = time.time()
    T = amp * np.sqrt(1.214966) * (S3((r - ra) / (rb - ra)) - 1.0)
    mo = TrapModel('D', x=x, T=T)
    AS = ActiveSolver(mo, Mtot, Rmax_kpc=400.0)
    if init is None:
        init = (d0['u'].copy(), np.diff(d0['M'])[:AS.J].copy())
    u, dM, M, act, Lam, res = AS.solve(init[0].copy(), init[1].copy())
    D = diagnostics(mo, u, M, Mtot); P = D['P']
    Pr = Profile(mo, u, M, Mtot)
    RA = Pr.R_analytic(); Rt = R_trap(Pr, mo, P['wr'])
    h1, ev, s, *_ = Pr.growth()
    tg = U.L / (C_LIGHT * s) / MYR if np.isfinite(s) else np.inf
    i50 = np.argmin(abs(r - D['R50']))
    lam400 = np.interp(400, r, D['lam'])
    print(f"T_inf/w_D={amp:5.3f} res={res:.0e} kkt={AS.kkt:+.1e} w_r={P['wr']:.5f} (omega={P['wr']/np.sqrt(1.214966)*omD:.4e}) p_coeur={P['p'][0]:.4f}"
          f" p(R50)={P['p'][i50]:.4f} d={P['d']:.4f} Rc={D['Rc']:.2f} R90={D['R90']:.1f} R50={D['R50']:.1f} R10={D['R10']:.1f}"
          f" lam(400)={lam400:.4f} e_g={100*D['eg']:.2f}% | R_base={RA['R']:+.4f} R_piege={Rt:+.4f} R_tot={RA['R']+Rt:+.4f}"
          f" min H1={h1:+.4f} t_croiss={tg:.2f} Myr  Omega_T(R50)/omega={T[i50]/P['wr']:.4f}"
          f" e={P["E"]:.6f} dOmega_T/dr(R50)={np.gradient(T, r)[i50]/P['wr']*P['wr']/np.sqrt(1.214966)*omD:.3e} s^-1/kpc [{time.time()-t0:.0f}s]", flush=True)
    if res < 1e-8:
        init = (u.copy(), dM.copy())
