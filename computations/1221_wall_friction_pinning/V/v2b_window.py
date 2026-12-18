"""1221 / V - Q1/C2 window: largest tau_u that still lets the MW domain label enough charge (r_ex' >= 0.9 / 0.95 r_ex),
to compare with the smallest tau_u that holds the wall (370-742 Gyr, v1).  Growth model of v2."""
import numpy as np
import v2_growth_damped as V2
for M0, kind, fr in [(1.2e12, "median", False), (1.2e12, "mean", False), (1.2e12, "median", True), (1.5e12, "median", False)]:
    print(f"M0={M0:.1e} {'frozen z=0' if fr else kind}, z_b = 6:")
    for tau in [30.0, 60.0, 100.0, 150.0, 200.0, 250.0, 300.0]:
        R, Rmax, Mlab, rexn, _ = V2.run(tau, M0, kind, 6.0, frozen=fr, dt=0.01)
        print(f"   tau_u = {tau:5.0f} Gyr: R(z=0) = {R:5.0f} kpc, labelled {Mlab:.2e}, r_ex' = {rexn:5.0f} kpc")
