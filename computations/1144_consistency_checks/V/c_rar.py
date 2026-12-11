"""Point C: RAR statistics of the law on SPARC (Lelli et al. 2017 cuts: Q<3, i>=30 deg, dV/V<0.1),
Upsilon_d = 0.5, Upsilon_b = 0.7; law g = g_b + psi_ph(g_b); control: MOND 'simple' function, same a0."""
import sys, glob, os
sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
import numpy as np
from core import law_q, A0
MRT = "/home/claude/depot_gkr/data/sparc/SPARC_Lelli2016c.mrt"; ROT = "/home/claude/depot_gkr/data/sparc/rotmod/"
meta = {}
for line in open(MRT):
    p = line.split()
    if len(p) < 18: continue
    try: meta[p[0]] = (float(p[5]), int(p[17])); float(p[1])
    except ValueError: pass
go, gb = [], []
for f in sorted(glob.glob(ROT + "*_rotmod.dat")):
    name = os.path.basename(f).replace("_rotmod.dat", "")
    inc, Q = meta[name]
    if Q >= 3 or inc < 30: continue
    d = np.loadtxt(f)
    R, V, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    Vbar2 = Vg * np.abs(Vg) + 0.5 * Vd * np.abs(Vd) + 0.7 * Vb * np.abs(Vb)
    m = (eV / V < 0.1) & (Vbar2 > 0) & (R > 0)
    go += list(V[m]**2 / R[m]); gb += list(Vbar2[m] / R[m])
go, gb = np.array(go), np.array(gb)
gl = gb + law_q(gb)
gs = gb * (0.5 + np.sqrt(0.25 + A0 / gb))
for lab, gp in [("law", gl), ("MOND simple", gs)]:
    r = np.log10(go) - np.log10(gp)
    print(f"{lab:12s}: N = {len(r)}, bias = {r.mean():+.4f} dex, scatter = {r.std(ddof=1):.4f} dex")
