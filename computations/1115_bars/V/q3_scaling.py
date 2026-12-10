#!/usr/bin/env python3
"""1115 V -- Q3: eta(g_CR/a0) from the family runs (GKR anchored-oscillator lower bound vs
isotropic halo of the same density), R(t) after 5 Gyr, and the ages implied for observed bars.
R(t) = R0 (1 + eta Om0 t)^beta, beta = 1 (fixed bar length) or 0.5 (bar growing as R_CR^0.5)."""
import numpy as np
from lib1115 import A0, GYR, q_of_g
# (Md, g/a0, f_ph, eta_GKR, eta_halo_same_density, Om_end) from log_family.txt (0.5-1.5 Gyr window)
fam = np.array([
    (2e9, 0.31, 0.77, 0.0488, 0.0104, 15.07),
    (5e9, 0.54, 0.67, 0.0388, 0.0070, 19.75),
    (1e10, 0.83, 0.57, 0.0281, 0.0072, 24.55),
    (2e10, 1.32, 0.46, 0.0263, 0.0050, 30.94),
    (4e10, 2.18, 0.34, 0.0194, 0.0037, 39.67),
    (7e10, 3.35, 0.25, 0.0123, 0.0044, 49.21),
    (1.2e11, 5.22, 0.17, 0.0081, 0.0022, 61.39)])
L = []
def P(s): print(s); L.append(s)
lg = np.log(fam[:, 1])
sG = np.polyfit(lg, np.log(fam[:, 3]), 1); sH = np.polyfit(lg, np.log(fam[:, 4]), 1)
P(f"fit eta_GKR  = {np.exp(sG[1]):.4f} (g/a0)^{sG[0]:.2f}")
P(f"fit eta_halo = {np.exp(sH[1]):.4f} (g/a0)^{sH[0]:.2f}   F = eta_GKR/eta_halo: " +
  ", ".join(f"{r[3]/r[4]:.1f}" for r in fam) + f"  (median {np.median(fam[:,3]/fam[:,4]):.1f})")
P(f"corr: d ln eta_GKR / d ln f_ph = {np.polyfit(np.log(fam[:,2]), np.log(fam[:,3]), 1)[0]:.2f}")
T5 = 5 * GYR
P("\nR after 5 Gyr from R0 = 1.2 (eta held at its value; Om0 = Om_end x (scaled to R0)):")
P("  g/a0  f_ph  | GKR: beta=1  beta=0.5 | halo same rho: beta=1  beta=0.5")
for r in fam:
    Om0 = r[5]
    out = []
    for eta in (r[3], r[4]):
        x = 1 + eta * Om0 * T5
        out += [1.2 * x, 1.2 * x ** 0.5]
    P(f"  {r[1]:4.2f}  {r[2]:4.2f}  |   {out[0]:5.2f}     {out[1]:5.2f}     |   {out[2]:5.2f}      {out[3]:5.2f}")
P("\nObserved bars: law f_ph at R_CR, GKR eta (fit), time for R to grow from 1.0 (beta=1) to observed value,")
P("and present dOm/dt = -eta Om^2:")
cases = [("Voie lactee", 229.0, 6.6, 35.5, 1.43), ("NGC 4264", 189.0, 2.8, 71.0, 0.9),
         ("NGC 4277", 148.0, 6.0, 25.0, 1.8), ("UGC 628", 111.0, 9.8, 11.3, 2.0)]
for name, V, R, Om, Rr in cases:
    g = V ** 2 / R / A0
    q = q_of_g(g * A0)[0] / A0; fph = q / g
    etaG = np.exp(sG[1]) * g ** sG[0]; etaH = np.exp(sH[1]) * g ** sH[0]
    res = []
    for eta in (etaG, etaH):
        R0 = min(1.0, Rr)
        Om0 = Om * Rr / R0
        t = (Rr / R0 - 1) / (eta * Om0) / GYR if Rr > R0 else 0.0
        tau = 1 / (eta * Om) / GYR      # present e-folding-like slowing time 1/(eta Om)
        res.append((t, tau, -eta * Om ** 2 * GYR))
    P(f"  {name:12s} g={g:4.2f} a0  f_ph(law)={fph:.2f}  eta_GKR={etaG:.4f} eta_halo={etaH:.4f} | "
      f"GKR: t(1.0->R)={res[0][0]:.2f} Gyr, 1/(eta Om)={res[0][1]:.2f} Gyr, dOm/dt={res[0][2]:.1f} | "
      f"halo: t={res[1][0]:.2f} Gyr, 1/(eta Om)={res[1][1]:.2f} Gyr, dOm/dt={res[1][2]:.1f}")
open("out_q3_scaling.txt", "w").write("\n".join(L) + "\n")
