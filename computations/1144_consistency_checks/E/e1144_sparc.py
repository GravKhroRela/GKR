"""Dossier 1144 (E), point C: SPARC charge budget at the last measured point, inventory Kravtsov x1 and x2."""
import sys, glob, os, numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1114/V")
from lib1114 import *
from q2_scan import inventory
files = sorted(glob.glob("/home/claude/depot_gkr/data/sparc/rotmod/*_rotmod.dat"))
ok = {1: 0, 2: 0}; n = 0; rexR = {1: [], 2: []}
for f in files:
    a = np.loadtxt(f, comments="#")
    if a.ndim == 1 or len(a) < 3: continue
    r, vg, vd, vb = a[:, 0], a[:, 3], a[:, 4], a[:, 5]
    vb2 = np.abs(vg) * vg + 0.5 * np.abs(vd) * vd + 0.7 * np.abs(vb) * vb
    Mb = max(vb2[-1], 1.0) * r[-1] / G * 1.0
    Rl = r[-1]; gb = max(vb2[-1], 1.0) / Rl
    Mph = Rl**2 * law_q(np.array([gb]))[0] / G
    n += 1
    for fac in (1, 2):
        try:
            h, rex = inventory(Mb, fac)
        except Exception:
            continue
        ok[fac] += int(h.Mc_tot >= Mph); rexR[fac].append(rex / Rl)
for fac in (1, 2):
    x = np.array(rexR[fac])
    print(f"x{fac}: budget covers phantom at R_last for {ok[fac]}/{n}; r_ex/R_last median={np.median(x):.2f}, fraction r_ex<R_last={np.mean(x<1):.3f}")
