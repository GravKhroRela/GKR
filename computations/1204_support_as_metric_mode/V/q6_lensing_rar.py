#!/usr/bin/env python3
"""V_1204 / script 5: Q6, rough effect on the weak-lensing RAR of a charge that lenses only a fraction f
of its dynamical mass.  Dynamics: g_obs = g_bar / (1 - exp(-sqrt(g_bar/g_dag))) (McGaugh+16, g_dag = 1.2e-10 m/s^2);
the charge supplies g_c = g_obs - g_bar ; lensing sees g_lens = g_bar + f g_c (baryons have gamma = 1).
Shift Delta = log10(g_lens/g_obs).  Deep-MOND limit: Delta -> log10 f.
"""
import numpy as np
gdag = 1.2e-10
def gobs(gb):
    return gb / (1 - np.exp(-np.sqrt(gb / gdag)))
fs = {"alpha=0 b=+1": 0.5, "alpha=0 b=-1": 1.5, "alpha=0.1 b=+": 0.51266, "alpha=1 b=+": 0.64645,
      "alpha=1.9 b=+": 0.88820, "alpha=1.9 b=-": 1.11180}
gbs = [1e-10, 1e-11, 1e-12, 1e-13, 1e-14, 1e-15]
out = ["Delta log10 (lensing RAR / dynamical RAR) at g_bar [m/s^2]:"]
out.append("   case            f      " + "  ".join(f"{g:8.0e}" for g in gbs))
for name, f in fs.items():
    row = []
    for gb in gbs:
        go = gobs(gb); gl = gb + f * (go - gb)
        row.append(np.log10(gl / go))
    out.append(f"   {name:14s} {f:6.4f}  " + "  ".join(f"{d:+8.3f}" for d in row))
out.append("   (deep-MOND asymptote = log10 f ; e.g. f = 0.5 -> -0.301 dex, f = 1.5 -> +0.176 dex)")
out.append("Comparison scale: Mistele+24 quote lensing systematics ~0.05 dex and stellar-mass systematics ~0.1 dex on g_obs;")
out.append("their lensing RAR continues the kinematic RAR (no offset reported) for g_bar >~ 1e-14 (LTG) / 1e-13 (ETG) m/s^2.")
txt = "\n".join(out); print(txt)
open(__file__.replace('.py', '_output.txt'), 'w').write(txt + "\n")
