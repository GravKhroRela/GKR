"""Dossier 1137 (E): offset check. Density centre of the live charge (shrinking sphere down to 3 kpc) and the
charge slopes measured about that centre instead of the fixed origin. Usage: centre1137.py prefix"""
import sys, numpy as np
pre = sys.argv[1]
N = int(np.fromfile(pre + "_part.bin", np.int64, 1)[0])
raw = np.fromfile(pre + "_pos.bin", np.float64)
x = raw[:3 * N].reshape(-1, 3); m = raw[3 * N:]
c = np.zeros(3); R = 100.0
while R > 3.0:
    s = np.linalg.norm(x - c, axis=1) < R
    c = (x[s] * m[s, None]).sum(0) / m[s].sum(); R *= 0.85
meta = np.load(pre + "_meta.npz"); rs = float(meta["rs"])
for lab, cc in (("origin", np.zeros(3)), ("density centre", c)):
    r = np.linalg.norm(x - cc, axis=1)
    e = np.logspace(0, 2, 21); rc = np.sqrt(e[1:] * e[:-1])
    Ml = np.array([m[r < k].sum() for k in e]) + np.interp(e, meta["rt"], meta["Mst"])
    rho = np.diff(Ml) / (4 / 3 * np.pi * np.diff(e**3))
    s5 = (rc >= 5) & (rc <= 20); s3 = (rc >= 3) & (rc <= 100)
    print(f"{pre} {lab}: offset={np.linalg.norm(cc):.2f} kpc, slope 5-20={-np.polyfit(np.log(rc[s5]), np.log(rho[s5]), 1)[0]:.2f}, "
          f"slope 3-100={-np.polyfit(np.log(rc[s3]), np.log(rho[s3]), 1)[0]:.2f}, Mlive(<10)={m[r < 10].sum():.2e}")
