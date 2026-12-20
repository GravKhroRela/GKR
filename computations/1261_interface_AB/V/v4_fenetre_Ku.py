"""V1261 - Q3/Q4 : seuil c* (min H1 = 0) du terme (c/C) lam(1-lam) q^2 dans la fenetre K_u (k = 0,125-0,42), variante zeta = 0,16."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1261/V")
from v3_autocoherent import *
from scipy.optimize import brentq
for k in (0.125, 0.2, 0.3, 0.42, 1.0):
    fn = '/home/claude/gkr/dossier_1255/V/' + (f'prof_D_k{k}_zeta.npz' if k != 1.0 else 'prof_D.npz')
    d0 = np.load(fn); Mtot = float(d0['Mtot']); u0 = d0['u'].copy()
    cache = {}
    def run(c):
        m = ModelS('D', k=k, x=d0['x'], zeta=0.16, cS=c, gname='wall')
        u, M, dm = fixed_point_S(m, u0.copy(), Mtot)
        Pr = LD.Profile(m, u, M, Mtot)
        ev = H1_min(Pr, c, 'wall')[0]
        D = diagnostics(m, u, M, Mtot)
        cache[c] = (ev[0], D, Pr.p)
        return ev[0]
    h0 = run(0.0)
    cs = brentq(run, 0.0, 4.0, xtol=1e-3)
    _, D, p = cache[cs]
    _, D0, p0 = cache[0.0]
    print(f"k={k}: min H1(c=0) = {h0:+.4f} ; c* = {cs:.3f} ; a c*: p {p0:.4f}->{p:.4f}, R50 {D0['R50']:.0f}->{D['R50']:.0f}, "
          f"R90 {D0['R90']:.0f}->{D['R90']:.0f}, ecart loi {100*D0['eg']:.2f}%->{100*D['eg']:.2f}%", flush=True)
