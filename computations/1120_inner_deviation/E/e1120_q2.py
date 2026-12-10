"""
1120 / E -- Q2: heat-flux push on the cold charge in galaxy centres (author's idea).
Charge at the law (v26 support): g_b - a_P = V'(q)  ->  q = law(g_b - a_P);  g_obs = g_b + q.
a_P(r) = 2 (sigma/m) L(<r) / (4 pi r^2 vbar),  L(<r) = P_in * M_c(<r)   (1117, V).
Units kpc, km/s, Msun, Gyr.
"""
import numpy as np
from scipy.optimize import brentq
G = 4.30091e-6; a0 = 1.132e-10 * 3.0857e19 / 1e6; c = 2.998e5
CM2G = 2.09e-10           # 1 cm^2/g in kpc^2/Msun
GYR = 1 / 0.9778          # 1 Gyr in kpc/(km/s)
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

def Vp(p): return 2 * p * ((1 - p / a0) ** -0.5 - 1)
def law(gb): return brentq(lambda p: Vp(p) - gb, 0, a0 * (1 - 1e-14)) if gb > 0 else 0.0

def galaxy(name, Mb, a, Pin, rs, vbar=0.1 * c):
    """Hernquist-like baryons (spherical, centre), charge at the law."""
    P(f"\n== {name}: M_b={Mb:.1e}, a={a} kpc, heating {Pin} (km/s)^2/Gyr per unit charge mass, vbar={vbar/c:.2f}c")
    P("   m(eV)   r(kpc)  g_b/a0   M_c(<r)   a_P/g_b    dlog g_obs (dex)")
    for m in (6e-3, 8e-3, 1e-2, 1.2e-2):
        sm = 1.48e15 * m**5 * CM2G
        for r in rs:
            gb = G * Mb * r / (r + a) ** 2 / r**1 * 1.0  # Hernquist: M(<r) = Mb r^2/(r+a)^2
            gb = G * Mb * r**2 / (r + a) ** 2 / r**2
            q = law(gb)
            Mc = q * r**2 / G
            L = Pin * Mc / GYR             # Msun (km/s)^2 per (kpc/(km/s)) -> (km/s)^3/kpc units
            aP = 2 * sm * L / (4 * np.pi * r**2 * vbar)
            q2 = law(max(gb - aP, 0))
            d = np.log10((gb + q2) / (gb + q))
            P(f"  {m:7.3g}  {r:6.2f}  {gb/a0:7.3f}  {Mc:9.2e}  {aP/gb:9.2e}   {d:+.4f}")

galaxy("Milky-Way-like centre (bar heating, 1117)", 6e10, 1.0, 534.0, (1, 2, 3, 5, 8))
galaxy("Milky-Way-like centre (bar x3: strong bar + star formation)", 6e10, 1.0, 1600.0, (1, 2, 3, 5))
galaxy("HSB unbarred (feedback only, 10% of bar)", 6e10, 1.0, 53.0, (1, 2, 3, 5))
galaxy("dwarf (feedback, 1117)", 5e8, 0.7, 75.0, (0.5, 1, 2, 3))
open("/home/claude/gkr/dossier_1120/E/out_e1120_q2.txt", "w").write("\n".join(out) + "\n")
