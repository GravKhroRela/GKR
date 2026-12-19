"""1230 / V - sanity checks of lib1230: PI0, spherical-collapse mapping (EdS-like limits, LCDM turnaround)."""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1230/V')
import numpy as np
from scipy.optimize import brentq
from lib1230 import *
print(f"growth D(1) = {growth_D(1.0):.4f} (LCDM, Om={OM})")
for d in [0.5, 1.0, 1.3, 1.5, 1.6]:
    D, f = shell_today(d)
    print(f"dL0 = {d:.2f}: Delta = {D:8.3f}, v/(H0 r) = {f:+.4f}")
dta = brentq(lambda d: shell_today(d)[1], 0.8, 1.5, xtol=1e-6)
Dta = shell_today(dta)[0]
print(f"turnaround today: dL0 = {dta:.4f}, Delta_ta = {Dta:.2f} x mean matter density = {Dta*OM:.2f} x rho_crit")
print(f"LG check (Karachentsev+09): M = 1.9e12 inside R0 = 0.96 Mpc -> Delta = {1.9e12/(4/3*np.pi*OM*RHOCRIT0*960**3):.1f}")
