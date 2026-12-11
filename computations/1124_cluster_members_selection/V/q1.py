"""Q1: selection in an inherited NFW halo of charge (charge = FC * NFW)."""
import numpy as np
from common import *

def delta(n, r, pen_fac):
    q = FC * n.g(r)
    rho = FC * n.rho(r)
    return U1(q) / (4 * np.pi * G) - rho * SIG**2 + pen_fac * RHOBAR_C * SIG**2

def neg_ranges(n, pen_fac, rmax_fac=5.0):
    r = np.logspace(-3, np.log10(rmax_fac * n.R200), 20000)
    d = delta(n, r, pen_fac)
    neg = d < 0
    ranges = []
    i = 0
    while i < len(r):
        if neg[i]:
            j = i
            while j + 1 < len(r) and neg[j + 1]: j += 1
            ranges.append((r[i], r[j])); i = j + 1
        else:
            i += 1
    return ranges

print(f"FC={FC:.3f} rho_crit={RHO_CRIT:.2f} rhobar_c={RHOBAR_C:.2f} Msun/kpc^3")
for label, mk in [('M500', nfw_from_M500), ('M200', NFW)]:
    print(f"\n=== masses interpreted as {label} ===")
    for M in [5e12, 1.2e13, 2.5e13]:
        n = mk(M)
        R500 = n.R_delta(500); M500 = n.M(R500)
        print(f"{label}={M:.2e}: M200={n.M200:.3e} c200={n.c:.2f} R200={n.R200:.0f} R500={R500:.0f} kpc M500={M500:.3e} "
              f"q(0)/a0={FC*2*np.pi*G*n.rhos*n.rs/A0:.3f}")
        for pn, pf in PEN.items():
            rg = neg_ranges(n, pf)
            s = ', '.join(f"[{a:.3g}, {b:.4g}] kpc = [{a/R500:.3g}, {b/R500:.3g}] R500" for a, b in rg) or 'nowhere'
            print(f"   pen={pn:6s} ({pf}): Delta<0 at {s}")
    # threshold mass for 'nowhere'
    for pn, pf in PEN.items():
        def has(lm):
            return len(neg_ranges(mk(10**lm), pf)) > 0
        lo, hi = 12.0, 14.5
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if has(mid): lo = mid
            else: hi = mid
        print(f"   largest {label} with some Delta<0 (pen {pn}): {10**lo:.3e}")

print("\n=== radius where charge field q = FC*G M(<r)/r^2 reaches a0 ===")
for M in [1e14, 1e15]:
    for label, mk in [('M200', NFW), ('M500', nfw_from_M500)]:
        n = mk(M)
        f = lambda r: FC * n.g(r) - A0
        q0 = FC * 2 * np.pi * G * n.rhos * n.rs
        r_a0 = brentq(f, 1e-4, n.R200) if q0 > A0 else 0.0
        # also with total (DM+baryon NFW) field
        f2 = lambda r: n.g(r) - A0
        r_a0t = brentq(f2, 1e-4, n.R200) if 2*np.pi*G*n.rhos*n.rs > A0 else 0.0
        print(f"{label}={M:.0e}: M200={n.M200:.3e} c={n.c:.2f} R200={n.R200:.0f} q(0)/a0={q0/A0:.3f} "
              f"r(q=a0)={r_a0:.0f} kpc ; with total NFW field (FC=1): {r_a0t:.0f} kpc")
# sensitivity: FC = 0.26/0.30 and 0.26/0.315
for fc in [0.26/0.30, 0.26/0.315, 1.0]:
    for M in [1e14, 1e15]:
        n = NFW(M)
        r = brentq(lambda r: fc*n.g(r) - A0, 1e-4, n.R200) if fc*2*np.pi*G*n.rhos*n.rs > A0 else 0
        print(f"  FC={fc:.3f} M200={M:.0e}: r(q=a0)={r:.0f} kpc")
