"""SPARC Q1-2 K_sp (charge = (Vobs^2 - Vbar^2) r/G, monotone; edge max(12.55 rhobar isothermal, 1.5 r_last)) -- 1102 V construction."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
from sparc import *
K1 = np.pi * SIGS**2 / (2 * G)
T, names = galaxies(int(sys.argv[1]) if len(sys.argv) > 1 else 2)
for nm in names:
    o = make(nm, T[nm], mode="obs", relaxed=True)
    print(f"{nm:12s} {T[nm]['Q']} {o.Vf:6.1f} {o.R:7.1f} {o.K_spont():.4e} {np.sqrt(o.K_spont()/K1):7.2f}", flush=True)
