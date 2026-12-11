"""Q1 sensitivity to charge fraction FC (Omega_m choice)."""
import numpy as np, common
from common import *
import q1
for om in [0.30, 0.31, 0.315, 0.32]:
    q1.FC = common.OM_C / om
    out = []
    for M in [5e12, 1.2e13]:
        n = nfw_from_M500(M); R500 = n.R_delta(500)
        rg = q1.neg_ranges(n, 12.6)
        out.append(f"M500={M:.1e}: outer edge {rg[-1][1]/R500:.3f} R500" if rg else "none")
    def has(lm): return len(q1.neg_ranges(nfw_from_M500(10**lm), 12.6)) > 0
    lo, hi = 12.5, 14
    for _ in range(30):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if has(mid) else (lo, mid)
    rr = []
    for M in [1e14, 1e15]:
        n = NFW(M); rr.append(brentq(lambda r: q1.FC * n.g(r) - A0, 1e-4, n.R200))
    print(f"Om_m={om}: FC={q1.FC:.3f} | {out} | M500 max={10**lo:.2e} | r(q=a0) M200=1e14,1e15: {rr[0]:.0f}, {rr[1]:.0f} kpc")
