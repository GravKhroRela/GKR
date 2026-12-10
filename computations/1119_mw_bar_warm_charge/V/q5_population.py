#!/usr/bin/env python3
"""1119 V -- Q3 summary of the corrected test-particle runs and Q5 population estimate.
eta = -dOm/dt / Om^2 (dimensionless), R(t) = R0 (1 + eta Om0 t)^beta, R0 = 1.2 as in 1115 V.
eta for high-surface-brightness discs: MW value scaled with the 1115 halo slope (g/a0)^-0.48."""
import re, glob, numpy as np
GYR = 1.0227
L = []
def P(s=""):
    print(s); L.append(s)
def mean_rate(fn):
    v = [float(x) for x in re.findall(r"dOm_p/dt = ([-0-9.]+)", open(fn).read())]
    return np.mean(v), v
P("Corrected test-particle runs (validated Eddington DF), bar of Chiba et al. (b = 0.28), slowing schedule:")
res = {}
for tag, files in [("law McM17, A=0.02", ["log_tp1119_law_s1.txt", "log_tp1119_law_s2.txt"]),
                   ("law McM17, A=0.01", ["log_tp1119_law_A001_s1.txt", "log_tp1119_law_A001_s2.txt"]),
                   ("1115 model E, corrected DF, A=0.02", ["log_tp1119_E1115_s1.txt", "log_tp1119_E1115_s2.txt"]),
                   ("law McM17 with the 1115 DF routine, A=0.02", ["log_tp1119_law_s1_DF1115.txt", "log_tp1119_law_s2_DF1115.txt"])]:
    m = [mean_rate(f)[0] for f in files]
    res[tag] = np.mean(m)
    P(f"  {tag:45s}: seeds {', '.join(f'{x:.2f}' for x in m)} -> mean {np.mean(m):.2f} +- {abs(m[0]-m[1])/2:.2f} km/s/kpc/Gyr")
P("  (1115 V published reference with its DF routine, model E: -3.9 and -4.3)")
P()
P("Density scalings at fixed potential (exactly linear for test particles):")
base02, base01 = res["law McM17, A=0.02"], res["law McM17, A=0.01"]
for nm, fac in [("Eilers-based rho(6.6), McM17 (0.0093/0.0123)", 0.0093 / 0.0123),
                ("Eilers-based, disc+20% (0.0074/0.0123)", 0.0074 / 0.0123),
                ("Eilers-based, disc-20% (0.0113/0.0123)", 0.0113 / 0.0123),
                ("law, disc-20% (0.0116/0.0123)", 0.0116 / 0.0123), ("law, disc+20% (0.0130/0.0123)", 0.0130 / 0.0123),
                ("McMillan NFW (0.0142/0.0123)", 0.0142 / 0.0123)]:
    P(f"  {nm:48s} x{fac:.2f}: A=0.02 -> {base02*fac:5.1f} ; A=0.01 -> {base01*fac:5.1f}")
P("  2-sigma window of Chiba, Friske & Schoenrich 2021: [-7.3, -1.7]; Archer et al.: -2.2 (+1.5/-2.5)")
P()
OM = 35.5
for tag in ("law McM17, A=0.02", "law McM17, A=0.01"):
    eta = -res[tag] / GYR / OM ** 2
    P(f"eta(MW, {tag}) = {eta:.4f}   (Archer et al. 0.0015; Zhang et al. 2025: 0.0025-0.004)")
    for g, Om0 in [(3.35, 49.21), (5.22, 61.39)]:
        e = eta * (g / 2.27) ** -0.48
        x = 1 + e * Om0 * 5 * GYR
        P(f"   HSB g/a0={g}: eta={e:.4f}  R(5 Gyr) from 1.2: beta=1 -> {1.2*x:.2f}, beta=1/2 -> {1.2*x**0.5:.2f}   (IFU mean 1.17)")
open("out_q5_population.txt", "w").write("\n".join(L) + "\n")
