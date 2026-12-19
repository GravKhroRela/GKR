"""P1(c) bis - history band of the galaxy/group switch vs z in inherited NFW halos:
birth (spontaneous, history-independent), coexistence (preferred), and the dispersion reading V200/sqrt2 vs sig*."""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1229/V')
import numpy as np
from scipy.optimize import brentq
from lib1229 import *

def outer(H, z, kind):
    r = np.logspace(np.log10(H.rs * 0.02), np.log10(H.R200 * 6), 3000)
    qc = np.minimum(G * (1 - FB) * H.M(r) / r**2, A0)
    gain = SIGS**2 * (1 - FB) * H.rho(r)
    if kind == "birth": cost = Pi0(z) + (U1(qc) + qc**2 / 2) / FOURPIG
    elif kind == "coex": cost = Pi0(z) / 2 + U1(qc) / FOURPIG
    else: cost = Pi0(z) / 4 + V(qc) / FOURPIG
    ok = (gain > cost) & (qc < A0)
    return r[ok].max() if ok.any() else 0.0
def M_at(z, target, kind):
    f = lambda lm: outer(nfw_from_M500(10**lm, z), z, kind) / nfw_from_M500(10**lm, z).R_delta(500) - target
    return 10**brentq(f, 10.5, 15.0, xtol=1e-4)
print(" z    E(z)   M500 birth->0.24R500   M500 coex->0.24R500   M500 'return'->0.24R500    sigma_iso=V200/sqrt2 at coex")
for z in [0.0, 0.5, 1.0, 1.5, 2.0]:
    mb = M_at(z, 0.24, "birth"); mc = M_at(z, 0.24, "coex")
    try: mr = M_at(z, 0.24, "ret")
    except Exception: mr = np.nan
    Hc = nfw_from_M500(mc, z)
    print(f"{z:3.1f}  {Ez(z):5.2f}   {mb:.2e} (x E: {mb*Ez(z):.2e})   {mc:.2e} (x E: {mc*Ez(z):.2e})   {mr:.2e}   {Hc.V200/np.sqrt(2):.0f} km/s  (c200={Hc.c:.1f})")
print("sig* =", SIGS, " sqrt(2) sig* =", np.sqrt(2) * SIGS)
print("Deep-law masses: M_sig = sig*^4/(G a0) =", f"{SIGS**4/(G*A0):.2e}", "; coexistence ceiling 4 M_sig =", f"{4*SIGS**4/(G*A0):.2e}",
      "; inner return (point mass, 2.20 sig*) ->", f"{(2.20*SIGS)**4/(G*A0):.2e}")
