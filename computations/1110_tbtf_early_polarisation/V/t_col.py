from thermal import *
from collapse import Dust
import time
o, T = equilibrium(2.9e5, 0.22, 1.8e9, 3.05)
for eps, dt in ((0.1, 4e-5), (0.1, 2e-5), (0.3, 4e-5), (0.5, 4e-5)):
    t0 = time.time(); D = Dust(T.r, T.Mr, 2.9e5, 0.22, eps=eps, dt=dt, z=3.05); m, s = D.evolve()
    print(f"eps={eps} dt={dt} rho150={m[0]:.2e}+/-{s[0]:.1e} M300={m[1]:.2e} Vmax={m[2]:.1f}  E0={D.E0:.3e} E1={D.E1:.3e} [{time.time()-t0:.0f}s]", flush=True)
# control: LCDM NFW in equilibrium (Jeans) through the same Dust code
p, r200, c = nfw_at(1.8e9, 3.05); rg = np.geomspace(1e-3, r200, 400); D = Dust(rg, p.M(rg), 2.9e5, 0.22, eps=0.0, z=3.05)
from sim import nfw_jeans_sigma
s_ = nfw_jeans_sigma(p, D.r, 3 * r200); D.v = D.rng.normal(0, 1, len(D.r)) * s_; D.j = D.r * s_ * np.sqrt(D.rng.normal(0,1,len(D.r))**2 + D.rng.normal(0,1,len(D.r))**2)
m, s = D.evolve(); print(f"NFW Jeans control: rho150={m[0]:.2e} (analytic {p.rho(0.15):.2e}) M300={m[1]:.2e} (analytic {p.M(0.3):.2e}) Vmax={m[2]:.1f} E0={D.E0:.3e} E1={D.E1:.3e}")
