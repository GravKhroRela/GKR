"""V-833 : détail des points mal classés par la meilleure paire locale (L3, M_b/M_c), avec et sans rognage ; époques des horloges."""
import sys, os
import numpy as np
sys.argv = [sys.argv[0], sys.argv[1] if len(sys.argv) > 1 else 'principal']
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'v833_tests.py')).read().split("LV = ['L1'")[0])
L3 = {zn: var(zn, 'L3') for zn in ZONES}; MM = {zn: var(zn, 'MbMc') for zn in ZONES}
for x3, xm in [(2.61e4, 0.12), (9.86e3, 0.12), (2.63e4, 0.0674)]:
    print(f"règle P si (L3 ≤ {x3:.3g} ET MbMc ≥ {xm}) sur TOUS les points (non rognés) :")
    for zn in ZONES:
        P = (L3[zn] <= x3) & (MM[zn] >= xm)
        bad = ~P if zn.startswith('P') else P
        print(f"   {zn}: {bad.sum()}/{len(P)} mal classés")
print("P3 points (L3, MbMc, rayon) :")
for a, b, r in zip(L3['P3'], MM['P3'], Z['P3__r'] / 3.0857e22): print(f"   L3={a:.3g}  MbMc={b:.3f}  r={r:.3f} Mpc")
