"""History: a dwarf polarised in the field (wall-bounded) is truncated at its Jacobi radius.
Start from the field minimiser (u~1) restricted to r<R_J and relax at the retained K."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
from core import *
K1 = np.pi * SIGS**2 / (2 * G); K = K1 * 10.7**2
for nm, s, rh, rp in [("Draco", 9.55, 0.19322, 58.0), ("Sculptor", 9.2, 0.22323, 44.9), ("Fornax", 12.1, 0.69533, 76.7)]:
    V = np.sqrt(3) * s
    of = cored_iso(V, rh, wall_radius(V, rh)); ff, uf = of.minimise(K)
    RJ = jacobi(V, rh, rp)
    ot = cored_iso(V, rh, RJ)
    u0 = np.interp(ot.r[:-1], of.r[:-1], uf)
    ft, ut = ot.minimise(K, u0)
    print(f"{nm}: field lam_max={np.sin(np.pi*uf.max()/2)**2:.3f} (F/sc={ff/of.Fscale():+.2e}); after truncation at R_J={RJ:.2f} kpc: u_max={ut.max():.2e} F/sc={ft/ot.Fscale():+.2e}")
