"""Q4: K_spont of the LMC (cored isothermal, V=90 km/s) truncated at its Jacobi radius."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
from core import *
K1 = np.pi * SIGS**2 / (2 * G)
for rc in (1.0, 2.0, 3.0):
    for D in (50.0, 100.0):
        for fac in (2.0, 3.0):
            R = jacobi(90.0, rc, D, fac=fac)
            o = cored_iso(90.0, rc, R)
            print(f"LMC rc={rc} D={D} fac={fac}: R_J={R:.1f} kpc  V_inf(Ks)={np.sqrt(o.K_spont()/K1):.1f} km/s")
# isolated wall-bounded LMC-like object for comparison
o = cored_iso(90.0, 2.0, wall_radius(90.0, 2.0)); print("LMC-like isolated: R=%.0f Vinf(Ks)=%.1f" % (o.r[-1], np.sqrt(o.K_spont()/K1)))
