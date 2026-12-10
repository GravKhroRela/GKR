"""Q2/Q3 contrast: collisionless (no thermalisation) charge, history anchored on Read's pre-infall M200 at z_inf,
polarisation re-evaluated on the fly (mode C or B), then dust (no tides, no accretion) for 2 Gyr after infall."""
from sim import *
import csv, sys
mode = sys.argv[1]
rows = [r for r in csv.DictReader(l for l in open("/home/claude/depot_gkr/data/astro/read2019_table1.csv") if not l.startswith("#"))]
for t in rows:
    if t["type"] != "dSph": continue
    zi = z_of_lookback(float(t["ttrunc"])); M200 = float(t["M200"]) * 1e9
    Mb = float(t["Mstar"]) * 1e6; ab = float(t["R12"])
    hist = lambda M0, zi=zi: hist_fakhouri(M0, z0=zi)
    Mz = hist(M200)
    zs = brentq(lambda z: Mz(z) / M200 - 0.25, zi, 15)           # start when 25% assembled
    s = Sim(Mb, ab, M200, zs, z_end=zi, mode=mode, N=10000, hist=hist)
    s.run()
    pre = [r for r in s.log if r["t"] > s.log[-1]["t"] - 1.0]
    fpol = np.mean([r["phase"] for r in s.log])
    rho_pre = np.mean([r["rho150"] for r in pre]); V_pre = np.mean([r["Vmax"] for r in pre]); M3_pre = np.mean([r["M300"] for r in pre])
    # infall: dust, no accretion
    s.mode = "dust"; s.phase = "dust"; s.accrete = lambda: None
    t_inf = s.t; s.t_end = s.t + 2.0 / GYR; s.log = []
    s.run()
    post = [r for r in s.log if r["t"] > t_inf * GYR + 0.7]
    rho_post = np.mean([r["rho150"] for r in post]); V_post = np.mean([r["Vmax"] for r in post])
    print(f"{t['name']:8s} mode={mode} z_start={zs:4.2f} z_inf={zi:4.2f} f_pol={fpol:4.2f} nflips={len(s.events)} | last Gyr before infall: rho150={rho_pre/1e8:5.2f} M300={M3_pre/1e6:5.1f} Vmax={V_pre:5.1f} "
          f"| 0.7-2 Gyr after: rho150={rho_post/1e8:5.2f} Vmax={V_post:5.1f} | obs {float(t['rho150']):.2f}", flush=True)
