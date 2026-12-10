"""1120 V -- non-spherical validation: Miyamoto-Nagai disc with b<<a (-> Kuzmin disc).
For a razor-thin Kuzmin disc |g_b| is a function of Phi_b off the plane, so W = g_b, curl A = 0
and the algebraic law is exact (Brada-Milgrom argument transposed to q, see 1113 V).
Expect delta -> 0 as b/a -> 0 (residual from finite thickness)."""
import numpy as np
import v1120_solver as S
from v1120_solver import *
out=[]
def P(s): print(s, flush=True); out.append(s)
def mn_rho(g, M, a, b):
    R, Z = g.R, g.Z; zb = np.sqrt(Z**2 + b**2)
    num = a * R**2 + (a + 3 * zb) * (a + zb) ** 2
    den = (R**2 + (a + zb) ** 2) ** 2.5 * zb**3
    return b**2 * M / (4 * np.pi) * num / den
g = Grid(3.0, 1.0)
for M in (5e10, 3e9):
  for b in (0.3, 0.1, 0.03):
    rho = mn_rho(g, M, 3.0, b); rho *= M / total_mass(g, rho)
    sol = solve(g, rho, it_max=200, tol=1e-7)
    gb, qR, qa, _ = midplane(g, sol)
    d = np.log10((gb + qR) / (gb + qa)); x = g.rc / 3.0
    P(f"MN M={M:.0e} a=3 b={b} (b/a={b/3:.3f}): it={len(sol['hist'])}")
    P("   " + "  ".join(f"r/a={x[i]:.2f}: g_b/a0={gb[i]/A0:.2f} d={d[i]:+.4f}" for i in [np.argmin(abs(x-v)) for v in (0.1,0.3,0.6,1,2,4)]))
open("out_kuzmin.txt","w").write("\n".join(out)+"\n")
