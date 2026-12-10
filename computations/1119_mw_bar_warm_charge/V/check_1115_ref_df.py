#!/usr/bin/env python3
"""1119 V -- audit of the 1115 V test-particle reference halo (lcdm_testparticle.py, halo=gkr):
sample its initial conditions exactly as that script does (N small) and compare the sampled velocity
dispersion with the isotropic Jeans dispersion of the same density in the same potential.
Also compare its Eddington f(E) with the validated inversion (eddington1119)."""
import sys, numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1119/V")
import eddington1119 as ED
L = []
def P(s=""):
    print(s); L.append(s)
for label, path, halo in [("1115 reference (model E law density)", "/home/claude/gkr/dossier_1115/V/lcdm_testparticle.py", "gkr"),
                          ("1115 code, McMillan NFW", "/home/claude/gkr/dossier_1115/V/lcdm_testparticle.py", "mcm")]:
    src = open(path).read()
    head = src[:src.index("X = r[:, None] * iso(n)")]
    head = head.replace('halo = sys.argv[1]; sched = sys.argv[2]; AMP = float(sys.argv[3]); N = int(sys.argv[4])',
                        f'halo="{halo}";sched="slow";AMP=0.02;N=60000')
    head = head.replace("seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1", "seed=7")
    head = head.replace("fE = np.maximum(fE, 0)", "fE_raw = fE.copy(); fE = np.maximum(fE, 0)")
    head = head.replace('pickle.load(open("mw_profiles.pkl", "rb"))', 'pickle.load(open("/home/claude/gkr/dossier_1115/V/mw_profiles.pkl", "rb"))')
    head = head.replace("from lib1115 import", "sys.path.insert(0, '/home/claude/gkr/dossier_1115/V'); from lib1115 import")
    ns = {}
    exec(head, ns)
    rg, rho, gacc, Psi, fE_raw, E_grid = ns["rg"], ns["rho"], ns["gacc"], ns["Psi"], ns["fE_raw"], ns["E_grid"]
    r, v = ns["r"], ns["v"]
    # Jeans
    w = rho * gacc
    cum = np.concatenate([np.cumsum((0.5 * (w[1:] + w[:-1]) * np.diff(rg))[::-1])[::-1], [0.0]])
    sJ = np.sqrt(cum / rho)
    E2, f2, _ = ED.eddington(rg, rho, Psi)
    fi = np.interp(E_grid, E2, f2)
    P(f"== {label}")
    P(f"  raw f(E) of the 1115 code negative (then clamped to 0) at {100*(fE_raw<0).mean():.0f} % of its energy grid;"
      f" sign agreement with validated f(E): {100*np.mean(np.sign(fE_raw)==np.sign(fi)):.0f} %")
    P("   r bin      N   sigma_1D sampled   sigma_Jeans (isotropic, target)")
    for a, b in [(0.5, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 10), (10, 15), (15, 25)]:
        m = (r >= a) & (r < b)
        P(f"  {a:4.1f}-{b:4.1f} {m.sum():6d}   {np.sqrt(np.mean(v[m]**2)/3):7.1f}          {np.interp(np.sqrt(a*b), rg, sJ):7.1f}")
open("out_check_1115_ref_df.txt", "w").write("\n".join(L) + "\n")
