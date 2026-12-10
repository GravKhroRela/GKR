from sim import *
import sys
M0 = M200_of_Vmax(float(sys.argv[2]))
s = Sim(1e6, plummer_a(1e6), M0, float(sys.argv[3]), z_end=float(sys.argv[4]), mode=sys.argv[1], N=int(sys.argv[5]))
s.run(verbose=False)
for rec in s.log[::10]:
    print(f"t={rec['t']:5.2f} z={rec['z']:5.2f} ph={rec['phase']} rho150={rec['rho150']:.2e} (nfw {rec['rho150_nfw']:.2e}) M300={rec['M300']:.2e} (nfw {rec['M300_nfw']:.2e}) "
          f"Vmax={rec['Vmax']:5.1f} (nfw {rec['Vmax_nfw']:5.1f}) Rdom={rec['Rdom']:5.1f} r200={rec['r200']:5.1f} Min200/Mtot={rec['Min200']/rec['Mtot']:.2f} K/Ku={rec["Kr"]:.2f} umax={rec["umax"]:.2f}")
for e in s.events[:40]: print(e)
