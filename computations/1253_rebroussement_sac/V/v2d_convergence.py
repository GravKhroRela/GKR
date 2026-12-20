"""Dossier 1253 - verifier V - convergence of the shell runs (median history, z_lab = 1, wall 410+300 today).
Run: python3 -I -B v2d_convergence.py > v2d_convergence_out.txt"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1253/V')
import numpy as np
from lib1253 import run, build_mah, Interior, T0, TU_GYR, a_of_t, t_of_a
from lib1229 import PI0, RHOCRIT0, OM
M0 = 1.3 * 1.2e12; MB = 6e10
t_mah, M_mah = build_mah(M0, "median")
def R200m(t):
    a = a_of_t(t); M = np.interp(t, t_mah, M_mah)
    return (3 * M / (4 * np.pi * 200 * OM * RHOCRIT0 / a**3))**(1 / 3)
tlab = float(t_of_a(0.5)); N = float(np.interp(tlab, t_mah, M_mah)) - MB
wf = lambda t: (410 / 360 * R200m(t), 300 / 360 * R200m(t))
for nsh, dt, seed in [(1000, 3e-4, 1), (2000, 3e-4, 1), (4000, 3e-4, 1), (2000, 1.5e-4, 1), (2000, 3e-4, 2), (2000, 3e-4, 3)]:
    out = run(M0=M0, kind="median", nsh=nsh, eps_spread=(0.02, 0.4), seed=seed, t_start=tlab, interior=Interior(N=N, Mb=MB),
              wall=wf, dt=dt, measure_from=tlab, nsample=700, t_init=tlab, r_label='wall')
    late = out['ts'] >= T0 - 1 / TU_GYR
    print(f"nsh={nsh} dt={dt} seed={seed}: P={out['P'][late].mean()/PI0:.3f} Pi0 (trapped {out['Ptr'][late].mean()/PI0:.3f}), "
          f"M_trap={out['Mtrap'][late].mean():.3e}, M_dust(<100)={np.interp(100, out['rbins'], out['Mdust_prof']):.2e}")
