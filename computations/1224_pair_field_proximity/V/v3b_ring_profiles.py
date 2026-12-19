"""V3b: profiles and convergence for v3 (same model)."""
import numpy as np
import v3_ring_relax as V3
from lib1224 import *
r = V3.r
print("\nprofiles lam(r) [convergence: tmax 4e5 vs 1.2e6]")
pts = [200, 250, 300, 350, 400, 450, 550, 650, 700, 750, 900]
print("h0  ring      tmax   | " + " ".join("%5d" % p for p in pts))
for h0, r1, r2 in [(0, 0, 0), (4, 400, 700), (16, 400, 700), (40, 300, 450)]:
    h = V3.ring(h0, r1, r2) if h0 else np.zeros_like(r)
    for tm in [4e5, 1.2e6]:
        l = lam_of(V3.relax(h, V3.u0, tmax=tm))
        print("%3d [%3d,%3d] %6.0e | " % (h0, r1, r2, tm) + " ".join("%5.3f" % np.interp(p, r, l) for p in pts))
