"""Dossier 1137 (E): measure the final charge profile (live + static remainder + deposited charge), beta (gNFW inner
slope on 3-100 kpc, r_s fixed), mean local slope 5-20 kpc, log r_core (cored NFW), gamma_tot (charge + final BCG
of the protocol, and also charge + simulated stars) on 0.003-0.03 R200. Usage: ana1137.py prefix Mstar Re [initial]"""
import sys, numpy as np
from scipy.optimize import least_squares
pre = sys.argv[1]; MS = float(sys.argv[2]); RE = float(sys.argv[3]); initial = len(sys.argv) > 4
meta = np.load(pre + "_meta.npz")
rs, R200 = float(meta["rs"]), float(meta["R200"]); rt, Mst = meta["rt"], meta["Mst"]
if initial:
    a = np.fromfile(pre + "_part.bin", dtype=np.float64, offset=8).reshape(-1, 7)
    r = np.linalg.norm(a[:, :3], axis=1); m = a[:, 6]
    dep_r = rt; dep_M = 0 * rt; depS = 0 * rt; sats = np.zeros((0, 5))
else:
    raw = open(pre + "_final.bin", "rb").read()
    N = np.frombuffer(raw[:8], np.int64)[0]; o = 8
    rm = np.frombuffer(raw[o:o + 16 * N], np.float64).reshape(-1, 2); o += 16 * N
    r, m = rm[:, 0], rm[:, 1]
    nb = np.frombuffer(raw[o:o + 8], np.int64)[0]; o += 8
    dep_r = np.frombuffer(raw[o:o + 8 * nb], np.float64); o += 8 * nb
    dep_M = np.frombuffer(raw[o:o + 8 * nb], np.float64); o += 8 * nb
    depS = np.frombuffer(raw[o:o + 8 * nb], np.float64); o += 8 * nb
    ns = np.frombuffer(raw[o:o + 8], np.int64)[0]; o += 8
    sats = np.frombuffer(raw[o:o + 40 * ns], np.float64).reshape(-1, 5)
edges = np.logspace(-0.3, 2.5, 57); rc = np.sqrt(edges[1:] * edges[:-1])
Ml = np.array([m[r < e].sum() for e in edges])
Mch_static = np.interp(edges, rt, Mst) + np.interp(edges, dep_r, dep_M - depS)
# surviving (not merged) satellites' charge near the centre is not added (they are off-centre clumps)
Mch = Ml + Mch_static
rho = np.diff(Mch) / (4 / 3 * np.pi * np.diff(edges**3))
cnt = np.array([((r >= edges[k]) & (r < edges[k + 1])).sum() for k in range(len(rc))])
fs = (rc >= 3) & (rc <= 100)
x, y = rc[fs], np.log(rho[fs]); wts = 1 / np.sqrt(1 + 1 / np.maximum(cnt[fs], 1))
gn = lambda p: (p[0] - p[1] * np.log(x / rs) - (3 - p[1]) * np.log(1 + x / rs) - y) * wts
beta = least_squares(gn, [y[0], 1.0], bounds=([-np.inf, 0], [np.inf, 2.5])).x[1]
cn = lambda p: (p[0] - np.log(10**p[1] + x) - 2 * np.log(rs + x) - y) * wts
lrc = least_squares(cn, [y[0] + np.log(x[0] * rs**2), 1.0], bounds=([-np.inf, -2], [np.inf, 3])).x[1]
s5 = (rc >= 5) & (rc <= 20)
loc = -np.polyfit(np.log(rc[s5]), np.log(rho[s5]), 1)[0]
sel = (rc >= 0.003 * R200) & (rc <= 0.03 * R200)
aB = RE / 1.815
rhoB = MS * aB / (2 * np.pi * rc * (rc + aB)**3)
gam = -np.polyfit(np.log(rc[sel]), np.log(rho[sel] + rhoB[sel]), 1)[0]
# simulated stars: seed + deposited stars (+ merged satellites inside the deposit)
Mseed, aseed = float(meta["Mseed"]), float(meta["aseed"])
Ms_sim = Mseed * edges**2 / (edges + aseed)**2 + np.interp(edges, dep_r, depS)
rhoS = np.diff(Ms_sim) / (4 / 3 * np.pi * np.diff(edges**3))
gam_sim = -np.polyfit(np.log(rc[sel]), np.log(rho[sel] + rhoS[sel]), 1)[0]
Mstar_in20 = np.interp(20, edges, Ms_sim)
merged = int((sats[:, 1] == 0).sum()) if len(sats) else 0
print(f"{pre}: beta={beta:.2f} slope5-20={loc:.2f} logrc={lrc:.2f} gamma_tot(BCG obs)={gam:.2f} gamma_tot(sim stars)={gam_sim:.2f} "
      f"M*sim(<20)={Mstar_in20:.2e} Mch(<10)={np.interp(10, edges, Mch):.2e} merged={merged}/{len(sats)} "
      f"counts5-20={cnt[s5].sum()}")
np.savetxt(pre + ("_prof0.txt" if initial else "_prof.txt"), np.c_[rc, rho, cnt])
