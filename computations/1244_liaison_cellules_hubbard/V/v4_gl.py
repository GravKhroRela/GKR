"""Q2: coefficients of the coarse-grained Ginzburg-Landau functional of lambda (pair-level dictionary,
rule 'only mixed exchanges switch off', A and B mobile), using the two-body surrogate of v2
(U(0) = 31/15 J_c, now [D, N] from the author's H_c, v5; threshold calibrated on the note's 0.25408).
K_u = (pi^2/2) n t_cm a^2 at the pole; t_cm = centre-of-mass hopping of the bound pair, from E_b(K)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1244/V")
import numpy as np
from scipy import integrate, special
from scipy.optimize import brentq
from lib1244 import *

out = []; p = out.append
CQ = (U_MIX - 4 * TC_MIX / W_WATSON) / TC_MIX**2
U = lambda t: U_MIX - CQ * t**2


def GK(E, ts):
    d = -2 * sum(ts) - E
    f = lambda s: np.exp(-d * s) * np.prod([special.ive(0, 2 * tt * s) for tt in ts])
    edges = np.concatenate(([0.0], np.logspace(-3, np.log10(60.0 / d), 80)))
    return sum(integrate.quad(f, a_, b_, limit=200, epsrel=1e-12, epsabs=0)[0] for a_, b_ in zip(edges[:-1], edges[1:]))


def Eb(t, Uv, K):
    ts = [2 * t * np.cos(Ki / 2) for Ki in K]
    bottom = -2 * sum(ts)
    lb = brentq(lambda lb: Uv * GK(bottom - np.exp(lb), ts) - 1, np.log(1e-3), np.log(Uv + 20), xtol=1e-14)
    return bottom - np.exp(lb)


p("x=t/J_c | b(x) | t_cm/t bound pair | tight limit 2x/U | K_u a/J_c=(pi^2/2)t_cm/J_c | sqrt(K/(n b J_c))/a | rms size/a")
for x in (0.02, 0.05, 0.1, 0.15, 0.2, 0.24):
    Uv = U(x); k = 0.05
    tcm = (Eb(x, Uv, (k, 0, 0)) - Eb(x, Uv, (0, 0, 0))) / k**2
    b, s, ps = pair_size_psep(x, Uv)
    Kua = np.pi**2 / 2 * tcm
    p(f"{x:5.2f} | {b:.5f} | {tcm/x:.4f} | {2*x/Uv:.4f} | {Kua:.4e} | {np.sqrt(Kua/b):.3f} | {s:.3f}")
p("unbound pair: t_cm/t = 1/2 exactly. Fisher-Rao form exact only when both are equal (loose pairs, x -> x_c).")
open("v4_gl_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
