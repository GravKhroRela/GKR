"""Q2/Q5: internal consistency of the note's A-fixed effective model (pp. 4-6).
Single-inversion band on the cubic lattice: eps(k) = E0(t) + 2K sum_i cos k_i, K = 0.618448 t^2/J_c,
E0(0) = J_c/5. Checks: threshold t_c = 0.160075, uniform cost 0.190165 J_c at t_c, 70% curve,
the chain n^3 law pi^2 K n^3/3, and the sign of the k->0 curvature (stiffness of a smooth modulation)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1244/V")
import numpy as np
from lib1244 import *

out = []; p = out.append
Kc = K_COEF * TC_LATT**2
p("== (A) uniform cost at threshold, from K alone ==")
p(f"12 K(t_c) = 12*0.618448103*0.160075^2 = {12*Kc:.6f} J_c   (note p.5: 0.190165)")
c2 = (0.2 - 6 * Kc) / TC_LATT**2
p(f"=> diagonal shift E0(t) = J_c/5 - c2 t^2/J_c with c2 = {c2:.5f} (deduced, not in the note)")
p(f"threshold condition E0 = 6K: t_c^2 = 0.2/(c2 + 6*0.618448) -> t_c = {np.sqrt(0.2/(c2+6*K_COEF)):.6f}")

p("\n== (B) the three curves of p.5 (units J_c) ==")
for frac in (0.0, 0.7, 1.0):
    t = frac * TC_LATT
    K = K_COEF * t**2; E0 = 0.2 - c2 * t**2
    ks = np.linspace(0, np.pi, 5)
    e = [E0 + 6 * K * np.cos(k) for k in ks]   # along (k,k,k): sum cos = 3 cos k
    p(f"t = {frac:.1f} t_c : eps(k,k,k) at k = 0, pi/4, pi/2, 3pi/4, pi : " + ", ".join(f"{v:.4f}" for v in e))

p("\n== (C) chain: energy of n hard-core inversions at the 1D threshold (E0 = 2K) ==")
K = 1.0
for n in (0.001, 0.01, 0.05, 0.1, 0.3):
    L = 200000
    k = 2 * np.pi * np.fft.fftfreq(L)
    eps = 2 * K - 2 * K * np.cos(k + np.pi)   # minimum 0 at k = 0 after shift
    Nf = int(round(n * L))
    e = np.sort(eps)[:Nf].sum() / L
    p(f"n = {n:<6} e(n)/(pi^2 K n^3/3) = {e/(np.pi**2*K*n**3/3):.5f}")

p("\n== (D) sign of the long-wavelength stiffness of the inversion density ==")
p("eps(k) - eps(0) = -2K sum(1-cos k_i) ~ -K k^2 a^2 < 0 around k = 0: a smooth modulation of the")
p("uniform inversion amplitude LOWERS the energy (minimum at (pi,pi,pi)). The positive envelope stiffness")
p("exists only around the staggered minimum, with coefficient K a^2 per inversion (kinetic, bare t).")
open("v1_inversions_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
