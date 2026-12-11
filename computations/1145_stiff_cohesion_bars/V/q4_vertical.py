#!/usr/bin/env python3
"""1145 V -- Q4b: vertical force at 1.1 kpc near the Sun with a stiff cohesion.
Linearised layer equation (1113 V): -kappa_perp d^2 q_z/dz^2 + mu q_z = g_bz  ->  q_z = (g_bz/mu) * K,
K = exp(-|z|/l)/(2 l), l^2 = kappa_perp/mu (transverse: q is radial in the plane, q_z is a
direction change).  Form A: kappa_perp = kappa.  Form B (cohesion on g = U1'(|q|) q_hat):
kappa_perp = kappa0 (U1'/q)^2 = kappa0 (1+mu)^2.  Protocol reading: l^2 = kappa0 U1''^2 / V''.
Baryons at R0 (McKee et al. 2015): thin stars 27.0 (h=0.30, exp), thick 6.4 (h=0.9), gas 13.7 (h=0.12).
Only the step-like (disc) part of g_bz is smoothed; the linear-in-z part (round charge, radial
term) is unchanged by a normalised symmetric kernel.  K_z/2piG = K0 + Delta, K0 = 86.5-95 (1113 V
exact models, median 92 of the 417-model scan)."""
import numpy as np
from lib1145 import A0, Vp, Vpp, mu

q = 2432.0                     # V_c = 229 at 8.2 kpc (1113 V)
m_ = mu(q); vpp = Vpp(q); u1pp = 1 + vpp
comps = [(27.0, 0.30), (6.4, 0.9), (13.7, 0.12)]
z = np.linspace(-40, 40, 160001); dz = z[1] - z[0]
def Sb_below(zz):
    a = np.abs(zz)
    return sum(S * (1 - np.exp(-a / h)) for S, h in comps)
S = np.sign(z) * Sb_below(z)
Stot = sum(c[0] for c in comps)
Z = 1.1
S11 = Sb_below(np.array([Z]))[0]
lines = []
def P(s):
    print(s); lines.append(s)
P(f"q_sun = {q/A0:.3f} a0, mu = V'/q = {m_:.3f}, V'' = {vpp:.3f}, U1'' = {u1pp:.3f}; Sigma_b(<1.1) = {S11:.1f}, total {Stot:.1f}")
P(f"layer under 1.1 without cohesion: (1/mu) Sigma_b(<1.1) = {S11/m_:.1f} Msun/pc2 (of {Stot/m_:.1f})")
def smoothed(l):
    if l < 1e-4:
        return S11
    k = np.exp(-np.abs(z) / l) / (2 * l)
    i = np.argmin(np.abs(z - Z))
    # convolution value at z = Z
    return np.sum(k[::-1] * 0 + np.exp(-np.abs(Z - z) / l) / (2 * l) * S) * dz
P("\n form  kappa   l_perp(V)  -> layer(<1.1) frac  Delta K_z/2piG  K_z/2piG (K0=86.5/92/95) | protocol l=sqrt(k U1''^2/V'') -> Delta")
rows = []
for form, kaps in [("A", [0.1, 1, 3, 10, 30, 50, 100]), ("B", [0.03, 0.1, 0.3, 1, 3, 5, 10])]:
    for kap in kaps:
        kperp = kap if form == "A" else kap * (1 + m_) ** 2
        l = np.sqrt(kperp / m_)
        lp = np.sqrt((kap if form == "A" else kap * u1pp ** 2) / vpp)
        C = smoothed(l); Cp = smoothed(lp)
        D = (C - S11) / m_; Dp = (Cp - S11) / m_
        frac = C / Stot
        P(f"  {form}  {kap:6.2f}   {l:6.2f}      {C/m_:5.1f}  {frac:4.2f}     {D:6.1f}        "
          f"{86.5+D:5.1f} {92+D:5.1f} {95+D:5.1f}   | l={lp:5.2f} Delta={Dp:6.1f} -> {92+Dp:5.1f}")
        rows.append((form, kap, l, D, lp, Dp))
P("\nTargets: Bovy & Rix 2013: 68 +- 4 ; Holmberg & Flynn 2004: 74 +- 6 (Msun/pc2)")
open("/home/claude/gkr/dossier_1145/V/out_q4_vertical.txt", "w").write("\n".join(lines) + "\n")
