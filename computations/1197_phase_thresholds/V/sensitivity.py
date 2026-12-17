"""Sensitivity: crossing mass at R500 under variants; stellar-mass multiplier for ellipticals."""
import numpy as np
from scipy.optimize import brentq
from halos import *


def make(M200, charge="inherited", gas_all=False, mstar_mult=1.0, gas=True):
    H = Halo(M200, charge, gas=gas)
    H.Mstar *= mstar_mult
    if gas_all and not H.has_gas:
        H.has_gas = True
        H.fgas500 = 0.125 * (H.M500 / 1e15)**0.135
        H.rc = 0.1 * H.R500
        H.Kgas = H.fgas500 * H.M500 / (H.R500 - H.rc * np.arctan(H.R500 / H.rc))
    return H


def crossings(**kw):
    lms = np.linspace(11, 15, 801)
    def f(l):
        H = make(10**l, **kw); b, h, p = H.fields(np.array([H.R500])); return h[0] / p[0] - 1
    vals = np.array([f(l) for l in lms])
    out = []
    for i in range(len(lms) - 1):
        if np.sign(vals[i]) != np.sign(vals[i + 1]):
            # discontinuity (gas switch) vs genuine root
            try:
                l = brentq(f, lms[i], lms[i + 1])
                H = make(10**l, **kw)
                if abs(f(l)) < 1e-3:
                    out.append(f"{H.M500:.2e}({'up' if vals[i+1]>vals[i] else 'down'})")
                else:
                    out.append(f"jump@{make(10**lms[i+1], **kw).M500:.2e}")
            except Exception:
                pass
    return out

print("h/p = 1 crossings at R500 (values = M500; 'up' = h/p rises through 1). Observed bascule M500 5e12-1.2e13, +-0.3 dex -> 2.5e12-2.4e13")
for name, kw in [("baseline inherited", {}),
                 ("full NFW", {"charge": "full"}),
                 ("inherited, gas at all masses", {"gas_all": True}),
                 ("full, gas at all masses", {"charge": "full", "gas_all": True}),
                 ("inherited, no gas", {"gas": False}),
                 ("inherited, M* x2", {"mstar_mult": 2.0}),
                 ("inherited, M* x2, gas all", {"mstar_mult": 2.0, "gas_all": True})]:
    print(f"  {name:32s}: {', '.join(crossings(**kw))}")

print("\nEllipticals: M_pred/M_law at 15 R_e and R500 vs stellar-mass multiplier (inherited, protocol gas rule)")
def M200_of(M500, **kw):
    return 10**brentq(lambda l: np.log10(make(10**l, **kw).M500 / M500), 10, 16)
for mult in (1, 2, 3, 5):
    row = []
    for M500 in (2e12, 3.5e12, 5e12):
        H = make(M200_of(M500, mstar_mult=mult), mstar_mult=mult)
        Re = 1.8153 * H.a_h
        r, *_ = H.ratio_pred_law(np.array([15 * Re, H.R500]))
        row.append(f"M500={M500:.1e}: {r[0]:.2f}/{r[1]:.2f}")
    print(f"  M* x{mult}: " + "  ".join(row))
