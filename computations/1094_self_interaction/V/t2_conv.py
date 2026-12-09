"""Convergence of k1/2 with start redshift z_i (V, 1094). Uses t2_growth."""
import numpy as np, sys
from t2_growth import khalf, T2, KPC2, h, H0, Oc, c
for kap_kpc2 in [1e-2, 1e-4, 1e-6]:
    kap = kap_kpc2*KPC2
    a_nr = (1.5*H0**2*Oc*kap*3/c**2)**(1/3)
    row = [f"kappa={kap_kpc2:.0e} kpc2 z_nr={1/a_nr:.2e}:"]
    for zi in [1e6, 1e7, 1e8]:
        row.append(f"zi={zi:.0e} k1/2={khalf(kap, z_i=zi)/h:.3f}")
    print("  ".join(row), flush=True)
