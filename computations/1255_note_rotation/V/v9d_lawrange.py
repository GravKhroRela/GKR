"""V1255 - Q3: radius up to which the law holds within 5 % and 10 % for each stock (profiles of v9b)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from lib1255 import *
from v2_profile import diagnostics
for fac in (1.0, 1.2, 1.5, 2.0, 2.6, 3.3, 4.4, 6.0):
    d = np.load(f'prof_D_stock{fac}.npz'); m = Model('D', x=d['x']); U = m.U
    D = diagnostics(m, d['u'], d['M'], float(d['Mtot']))
    r = D['r']; dg = np.abs(D['dg'])
    sel = r > 5
    r5 = r[sel][np.argmax(dg[sel] > 0.05)]; r10 = r[sel][np.argmax(dg[sel] > 0.10)]
    j = np.argmax(np.where(r < D['Rc'] + 1, dg, 0))
    print(f'stock x{fac}: M_c={U.msun(float(d["Mtot"])):.2e} Rc={D["Rc"]:.0f} R90={D["R90"]:.0f} R50={D["R50"]:.0f}  law within 5% up to {r5:.0f} kpc, 10% up to {r10:.0f} kpc ; max dev {100*dg[j]:.0f}% at {r[j]:.0f} kpc ; lam there {D["lam"][j]:.3f}')
