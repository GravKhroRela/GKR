"""1220 / V - Q3 (B) continued (accretion stream counted as extra density in the wall, in + out, F(v) <= sig*^2): is the upper bound (dust at full density + accretion counted outward) still < 1 for
walls wider than 600 kpc, for c200 +/- 0.11 dex and sig* = 235-260 km/s?  (F scales with nothing but Pi, K_u, q;
P_dust scales as sig*^2.)  MW, NFW dust M200 = 1.5e12 (most favourable), wall inner edge at r_ex = 180 kpc and 250 kpc."""
import numpy as np
from lib1220 import *

g = SAMPLE[2]
worst = (0, None)
for M in [1.5e12, 2.0e12]:
    for dc in [-0.11, 0.0, 0.11]:
        H = NFW(M, c=c_DM14(M) * 10**dc)
        Macc = (1 - FB) * Mdot_F10(M, 0.0, "mean") * GYR
        for sig in [235.0, 248.0, 260.0]:
            for R in [180.0, 250.0]:
                for w in [600.0, 900.0, 1200.0, 2000.0]:
                    F = F_wall(g, R, g.Mc, w)[0]
                    t = (np.arange(6000) + 0.5) / 6000
                    r = R + w * t
                    sp = 30 * t**2 * (1 - t)**2 / w
                    u = 1 - t**3 * (10 - 15 * t + 6 * t**2)
                    lamp = (np.pi / 2) * np.sin(np.pi * u) * sp
                    Pd = sig**2 * np.sum(H.rho_c(r) * lamp) * (w / 6000)
                    Pa = sig**2 * np.sum(2 * Macc / (4 * np.pi * r**2 * np.sqrt(2) * g.Vf) * lamp) * (w / len(t))   # in+out stream, F(v) <= sig*^2
                    ratio = (Pd + Pa) / F
                    if ratio > worst[0]:
                        worst = (ratio, (M, dc, sig, R, w, F / PI0, Pd / PI0, Pa / PI0))
                    if sig == 248.0 and dc == 0.0:
                        print(f"  M200={M:.1e} R={R:4.0f} w={w:5.0f}: F={F/PI0:5.2f} P_dust={Pd/PI0:5.2f} P_acc={Pa/PI0:5.3f} ratio={ratio:.3f}"
                              f"  (ratio without accretion {Pd/F:.3f})")
print("worst case (M200, dlog c, sig*, R, w, F, P_dust, P_acc):", worst[1], f"ratio = {worst[0]:.3f}")
