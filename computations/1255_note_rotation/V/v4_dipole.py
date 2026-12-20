"""V1255 - Q1: dipole curvature (analytic eq. 17.2 vs 2D finite difference), frozen-matter H_1, growth time."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np, time
from lib1255 import *
from lib_dipole import *
for c in sys.argv[1:] or ['D', 'A', 'B']:
    t0 = time.time()
    d = np.load(f'prof_{c}.npz')
    m = Model(c, x=d['x'])
    Pr = Profile(m, d['u'], d['M'], float(d['Mtot']))
    A = Pr.R_analytic()
    print(f"case {c}: N={A['N']:.6f} grad={A['grad']:+.5f} field={A['field']:+.5f} cohesion={A['Dk']:+.2e} R_analytic={A['R']:+.6f}", flush=True)
    for eps in (1e-3, 2e-3):
        print(f"   R_fd(eps={eps}) = {Pr.R_fd(eps):+.6f}", flush=True)
    h1, ev, s, vec = Pr.growth()
    U = m.U
    print(f"   min H_1 = {h1:+.5f} (next {ev[1]:+.5f}) ; s = {s:.5f} ; growth time L/(c s) = {U.L/(C_LIGHT*s)/MYR:.4f} Myr ;"
          f" without phase coupling 1/sqrt(-H1): {U.L/(C_LIGHT*np.sqrt(-h1))/MYR:.3f} Myr", flush=True)
    for fr in (1e-9, 1e-6):
        h1b, evb, sb, _ = Pr.growth(freg=fr)
        print(f"   (f regularisation {fr:g}: s = {sb:.5f}, t = {U.L/(C_LIGHT*sb)/MYR:.4f} Myr)")
    r = m.x[1:-1] * U.Lkpc
    j = np.argmax(np.abs(vec)); print(f"   unstable mode peaks at r = {r[j]:.0f} kpc ; half-max range {r[np.abs(vec)>0.5*np.abs(vec).max()].min():.0f}-{r[np.abs(vec)>0.5*np.abs(vec).max()].max():.0f} kpc  [{time.time()-t0:.0f}s]")
