"""V1255 - Q4(c): rigid translation of the wall: inner ramp (between carriers and wall) of variable width,
flat beyond (the whole wall moves rigidly). Position-blind terms (gradient, clock, any stiffness) only act in the ramp."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from lib1255 import *
import lib_dipole as LD
d = np.load('prof_D.npz'); m = Model('D', x=d['x']); U = m.U
Pr = LD.Profile(m, d['u'], d['M'], float(d['Mtot']))
for x0, W in ((0.52, 0.5), (0.52, 0.25), (0.52, 0.1), (0.52, 0.03), (0.70, 0.3), (0.90, 0.3)):
    xi = lambda t, x0=x0, W=W: LD.S3((t - x0) / W) - LD.S3((t - 4.0) / 1.0)
    dxi = lambda t, x0=x0, W=W: LD.dS3((t - x0) / W) / W - LD.dS3((t - 4.0) / 1.0)
    R = Pr.R_analytic(xi=xi, dxi=dxi, xmax=6.0, n=400001)
    print(f'inner ramp {x0*U.Lkpc:.0f}-{(x0+W)*U.Lkpc:.0f} kpc: R = {R["R"]:+.4f}  (gradient {R["grad"]:+.4f}, field {R["field"]:+.4f})')
