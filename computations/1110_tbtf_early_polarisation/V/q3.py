"""Q3: thermalised polarised state at infall -> dust -> cold collapse. 8 Read+2019 dSphs and LCDM massive subhaloes."""
from thermal import *
from collapse import Dust
import csv, sys
rows = [r for r in csv.DictReader(l for l in open("/home/claude/depot_gkr/data/astro/read2019_table1.csv") if not l.startswith("#"))]
eps_list = (0.3, 0.5)
print("# name z_inf M200 Mb R12 | Ksp/Ku | NFW rho150 | thermal-eq rho150 Vmax | after collapse rho150 (eps=0.1, 0.3) [1e8] | obs rho150 +/-")
for t in rows:
    if t["type"] != "dSph": continue
    z = z_of_lookback(float(t["ttrunc"])); M200 = float(t["M200"]) * 1e9
    Mb = (float(t["Mstar"]) + float(t["Mgas"])) * 1e6; ab = float(t["R12"])
    o, T = equilibrium(Mb, ab, M200, z)
    obs = float(t["rho150"]); ep = float(t["rho150_ep"]); em = float(t["rho150_em"])
    if not o["pol"]:
        # non-polarised before infall: dust NFW, no change
        print(f"{t['name']:8s} {z:4.2f} {M200:.1e} {Mb:.1e} {ab:.2f} | {o['Ksp0']:5.2f} non-pol | NFW {o['nfw_rho150']/1e8:5.2f} | -- | stays NFW {o['nfw_rho150']/1e8:5.2f} | obs {obs:.2f} +{ep:.2f}/-{em:.2f}", flush=True)
        continue
    res = []
    for eps in eps_list:
        D = Dust(T.r, T.Mr, Mb, ab, eps=eps, z=z)
        m, s = D.evolve()
        res.append((m, s))
    print(f"{t['name']:8s} {z:4.2f} {M200:.1e} {Mb:.1e} {ab:.2f} | {o['Ksp0']:5.2f} POL | NFW {o['nfw_rho150']/1e8:5.2f} | eq {o['rho150']/1e8:5.2f} Vmax {o['Vmax']:5.1f} | "
          + " ".join(f"{m[0]/1e8:6.2f}+/-{s[0]/1e8:4.2f} (Vmax {m[2]:5.1f}, M300 {m[1]/1e6:6.0f}e6)" for m, s in res) + f" | obs {obs:.2f} +{ep:.2f}/-{em:.2f}", flush=True)
print("\n# LCDM massive subhaloes: NFW of Vmax(infall) at z_inf, Mb grid")
for Vi in (30, 45, 60):
    for z in (1.0, 3.0):
        M = M200_of_Vmax(Vi, z)
        for Mb in (1e5, 1e7):
            o, T = equilibrium(Mb, plummer_a(Mb), M, z)
            if not o["pol"]:
                print(f"Vinf={Vi} z={z} Mb={Mb:.0e} | {o['Ksp0']:5.2f} non-pol | NFW {o['nfw_rho150']/1e8:5.2f}", flush=True); continue
            D = Dust(T.r, T.Mr, Mb, plummer_a(Mb), eps=0.3, z=z); m, s = D.evolve()
            print(f"Vinf={Vi} z={z} Mb={Mb:.0e} | {o['Ksp0']:5.2f} POL | NFW {o['nfw_rho150']/1e8:5.2f} | eq {o['rho150']/1e8:5.2f} Vmax {o['Vmax']:5.1f} | collapse(eps=0.3) {m[0]/1e8:6.2f}+/-{s[0]/1e8:4.2f} Vmax {m[2]:5.1f}", flush=True)
