"""Q2 extra: dilution D giving excess = 0.45 M_gas at R500; zone boundaries in R500 units."""
import numpy as np
from q2_relay import Halo
from common import G, pstar
print("D such that (M500/D - M_law)/M_gas = 0.45 (0.40-0.50 range) at R500")
for label, kw in [("bas", dict(f500_scale=0.5)), ("fid", dict(f500_scale=1.0)), ("haut", dict(f500_scale=1.5)), ("fermeture", dict(f500_abs=1.0))]:
    row=[]
    for lm in [13.0, 13.5, 14.0, 14.5, 15.0]:
        H=Halo(10**lm, **kw); r=H.r500; ml=r**2*pstar(H.gb(r))[0]/G; mg=H.mgas(r)
        Ds=[H.m500/(ml+f*mg) for f in (0.5,0.45,0.4)]
        row.append(f"{lm}: {Ds[1]:.2f} [{Ds[0]:.2f}-{Ds[2]:.2f}]")
    print(label, " | ".join(row))
print("\nfiducial gas, D=1: zone g_c>p* in kpc and R500 units")
for lm in np.arange(10,15.01,0.5):
    H=Halo(10**lm); d=H.summary(1.0)
    print(lm, [round(c,1) for c in d['cross']], [round(c/H.r500,3) for c in d['cross']], 'sign_in', d['sign_in'], 'gc(1e-3R200)/a0', round(H.h.g(1e-3*H.h.r200)/3493,3))
