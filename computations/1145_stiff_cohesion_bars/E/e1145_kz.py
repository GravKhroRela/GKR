#!/usr/bin/env python3
"""1145 E -- Q4b: vertical spreading of the disc-plane charge layer by the cohesion near the Sun.
Kernel exp(-|z|/l)/(2l) (Green function of V'' dq - kappa dq'' = source), l^2 = kappa_eff/s,
s = V'' (longitudinal) or V'/q (transverse) bracket; convolved with a sech^2 layer of z0 = 0.15 kpc.
Fraction of the layer inside |z| < 1.1 kpc; change of K_z/2piG relative to the v26 cohesion (0.1 kpc^2)."""
import sys, numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1115/V")
from lib1115 import A0, Vp, Vpp, q_of_g
out = []
def P(s): print(s); out.append(s)
g = 229.0 ** 2 / 8.2
q = q_of_g(g)[0]
s_par, s_per = Vpp(q), Vp(q) / q; U2 = 1 + s_par
P(f"Sun: g = {g/A0:.2f} a0, q = {q/A0:.3f} a0, V'' = {s_par:.2f}, V'/q = {s_per:.2f}, U1'' = {U2:.2f}")
z = np.linspace(-15, 15, 30001); dz = z[1] - z[0]
lay = 1 / np.cosh(z / 0.15) ** 2; lay /= lay.sum() * dz
def frac(l):
    if l < 1e-4: prof = lay
    else:
        ker = np.exp(-abs(z) / l) / (2 * l); prof = np.convolve(lay, ker, mode="same") * dz
    return prof[abs(z) < 1.1].sum() * dz / (prof.sum() * dz)
SL = 24.0   # Msun/pc^2, layer column near the Sun (1113: 21-27)
f0p = frac(np.sqrt(0.1 / s_par)); f0q = frac(np.sqrt(0.1 / s_per))
P(f"v26 (kappa=0.1): l_par {np.sqrt(0.1/s_par):.2f} l_perp {np.sqrt(0.1/s_per):.2f} kpc, frac in 1.1 kpc {f0p:.3f}/{f0q:.3f}")
for form, k in [("A", 0.3), ("A", 1.0), ("A", 2.0), ("B", 0.01), ("B", 0.03), ("B", 0.05), ("B", 0.1), ("B", 0.3)]:
    ke = k if form == "A" else k * U2 ** 2
    lp, lq = np.sqrt(ke / s_par), np.sqrt(ke / s_per)
    fp, fq = frac(lp), frac(lq)
    P(f"  {form} {k:5.2f}: kappa_eff {ke:6.2f} kpc^2, l_par {lp:.2f} l_perp {lq:.2f} kpc, frac {fp:.3f}/{fq:.3f}, "
      f"dK_z/2piG = {-(f0p-fp)*SL:5.1f} / {-(f0q-fq)*SL:5.1f} Msun/pc^2 (from median 92)")
open("out_e1145_kz.txt", "w").write("\n".join(out) + "\n")
