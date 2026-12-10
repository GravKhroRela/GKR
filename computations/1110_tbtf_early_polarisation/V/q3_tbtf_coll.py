"""C3 TBTF part, collisionless contrast: LCDM subhaloes of Vmax(infall) 30-60 at z_inf=1,3, Mb=1e6, mode C vs dust."""
from sim import *
import sys
mode = sys.argv[1]
for Vi in (30, 45, 60):
    for zi in (1.0, 3.0):
        M200 = M200_of_Vmax(Vi, zi); Mb = 1e6
        hist = lambda M0, zi=zi: hist_fakhouri(M0, z0=zi)
        Mz = hist(M200); zs = brentq(lambda z: Mz(z) / M200 - 0.25, zi, 15)
        s = Sim(Mb, plummer_a(Mb), M200, zs, z_end=zi, mode=mode, N=10000, hist=hist); s.run()
        rho_nfw = nfw_at(M200, zi)[0].rho(0.15)
        s.mode = "dust"; s.phase = "dust"; s.accrete = lambda: None
        t_inf = s.t; s.t_end = s.t + 2.0 / GYR; s.log = []; s.run()
        post = [r for r in s.log if r["t"] > t_inf * GYR + 0.7]
        print(f"Vinf={Vi} z_inf={zi} mode={mode} rho150_after={np.mean([r['rho150'] for r in post])/1e8:5.2f} Vmax_after={np.mean([r['Vmax'] for r in post]):5.1f} NFW_analytic={rho_nfw/1e8:5.2f}", flush=True)
