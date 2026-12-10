"""Q2 contrast: collisionless charge along the mean history to z=0, phase re-evaluated on the fly."""
from sim import *
import sys
mode = sys.argv[1]
for V0 in (30, 40, 60):
    M0 = M200_of_Vmax(V0); Mz = hist_fakhouri(M0)
    zs = brentq(lambda z: Mz(z) / M0 - 0.25, 0, 15)
    for Mb in (1e5, 1e7):
        s = Sim(Mb, plummer_a(Mb), M0, zs, z_end=0.0, mode=mode, N=10000); s.run()
        L = s.log
        for lo, hi in ((zs, 2.0), (2.0, 1.0), (1.0, 0.0)):
            sel = [r for r in L if hi <= r["z"] <= lo]
            if not sel: continue
            m = lambda k: np.mean([r[k] for r in sel])
            print(f"V0={V0} Mb={Mb:.0e} mode={mode} z=[{lo:4.2f},{hi:3.1f}] f_pol={m('phase'):4.2f} rho150={m('rho150')/1e8:5.2f} [NFW {m('rho150_nfw')/1e8:5.2f}] "
                  f"M300={m('M300')/1e6:5.1f} [NFW {m('M300_nfw')/1e6:5.1f}] Vmax={m('Vmax'):5.1f} [NFW {m('Vmax_nfw'):5.1f}] Vmax_peak={max(r['Vmax'] for r in sel):5.1f} "
                  f"Mtot={m('Mtot'):.2e} in r200={m('Min200')/m('Mtot'):4.2f}", flush=True)
        print(f"   flips={len(s.events)}", flush=True)
