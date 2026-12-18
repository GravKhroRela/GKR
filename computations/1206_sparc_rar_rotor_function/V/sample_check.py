"""Which Q<=2, Inc>=30 galaxies lose all their points with the errV/Vobs<0.1 cut."""
import numpy as np
from rar_core import load_table, load_curves
tab, cur = load_table(), load_curves()
base = [n for n in cur if tab[n]["Q"] <= 2 and tab[n]["Inc"] >= 30]
print("galaxies with Q<=2 and Inc>=30:", len(base))
npts = 0
for n in sorted(base):
    d = cur[n]
    m = (d[:, 0] > 0) & (d[:, 1] > 0) & (d[:, 2] / d[:, 1] < 0.1)
    npts += m.sum()
    if m.sum() == 0:
        print(f"  no point left: {n} (Npts={len(d)}, Inc={tab[n]['Inc']}, Q={tab[n]['Q']})")
print("points:", npts)
