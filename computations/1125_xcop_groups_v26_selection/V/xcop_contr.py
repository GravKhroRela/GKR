"""Apply the C3 contradiction rules to X-COP points (diagnostic)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xcop
for beta in (0.0, 0.4):
    for r in xcop.rows:
        for d in xcop.analyse(r, beta):
            t = ''
            if d['obs'] == 'above' and not d['np_stable']: t = 'A'
            elif d['obs'] == 'law' and not d['p_stable'] and d['np_stable']: t = 'L'
            elif d['obs'] == 'below' and d['p_stable'] and not d['np_stable']: t = 'B'
            if t or (d['rad'] == 'R200'):
                print(f"beta={beta} {r['name']:8s} {d['rad']:7s} ratio={d['ratio']:.2f} {d['obs']:5s} NP={d['np_stable']} P={d['p_stable']} E'(1)_phi={d['e1']:.2e} -> {t}")
