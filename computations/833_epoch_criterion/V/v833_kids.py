"""V-833 : the obstacle of 832 — KiDS beyond R200 (cold) against Lyman-alpha, in variables L1–L7."""
import sys, os
import numpy as np
sys.argv = [sys.argv[0], sys.argv[1] if len(sys.argv) > 1 else 'main']
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'v833_tests.py')).read().split("LV = ['L1'")[0])
m = Z['A2__vir'] == 0
for v in ['L1', 'L2', 'L3', 'L4', 'L5', 'L6', 'L7', 'MbMc']:
    a = var('A2', v)[m]; p = var('P2', v); p1 = var('P1', v)
    print(f"{v:5s}: KiDS > R200 ({m.sum()} pts) {a.min():.3g} – {a.max():.3g} | Lyα {p.min():.3g} – {p.max():.3g} | linear {p1.min():.3g} – {p1.max():.3g}")
