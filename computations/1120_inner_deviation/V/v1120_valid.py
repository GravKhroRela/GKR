"""1120 V -- validation: spherical sources, where the algebraic law is exact."""
import numpy as np, time
from v1120_solver import *
out = []
def P(s): print(s); out.append(s)
for fine in (1.0, 1.5):
    g = Grid(3.0, fine)
    for lab, comps in (("Plummer M=5e10 a=3", [dict(kind="plummer", M=5e10, a=3.0)]),
                       ("Plummer M=2e9 a=3 (deep)", [dict(kind="plummer", M=2e9, a=3.0)]),
                       ("Hernquist M=5e10 a=1", [dict(kind="hern", M=5e10, a=1.0)])):
        t = time.time()
        rho = density(g, comps); sol = solve(g, rho, it_max=150, tol=1e-8)
        gb, qR, qa, _ = midplane(g, sol)
        r = g.rc
        # analytic Newtonian
        M = comps[0]["M"]; a = comps[0]["a"]
        if comps[0]["kind"] == "plummer":
            gan = G * M * r / (r**2 + a**2) ** 1.5
        else:
            gan = G * M / (r + a) ** 2
        d = np.log10((gb + qR) / (gb + qa))
        P(f"fine={fine} {lab}: grid {g.nr}x{g.nz}, it={len(sol['hist'])}, last res {sol['hist'][-1][1]:.1e},"
          f" dq {sol['hist'][-1][2]:.1e}, {time.time()-t:.0f}s")
        for rx in (0.3, 0.6, 1, 2, 3, 6, 9, 15, 24):
            i = np.argmin(abs(r - rx))
            P(f"   r={r[i]:6.2f}  g_b num/an={gb[i]/gan[i]:.4f}  g_b/a0={gb[i]/A0:7.3f}  "
              f"delta_exact-alg = {d[i]:+.4f} dex")
open("out_valid.txt", "w").write("\n".join(out) + "\n")
