"""Check 3: (i) lapse-only response is O(k^4): c_pp(k)/k^4 -> const < 0;
(ii) mass dependence of the k^2 coefficients; fit of the universal (infrared, covariant)
M^2 ln M term, predicted by the heat kernel for 8 Dirac fermions:
  1/(8 pi G) contains  +(1/(3 pi^2)) M^2 ln M   (i.e. -(1/3pi^2) M^2 ln(b/M)),
  so K_tot -> +1/(3pi^2), K_pq -> +1/(3pi^2), K_qq -> -1/(3pi^2), K_pp -> 0.
(iii) per-link hop expectation t(M): the 'mean' - 'avgf' difference in K_tot equals -t/2.
"""
import sys
import numpy as np
from common import second_order_density, transverse_quarter_grid
from kexpansion import run

Nx, Nt = 800, 200
S, W = transverse_quarter_grid(Nt)
pxg = 2 * np.pi * (np.arange(Nx) + 0.5) / Nx - np.pi

print("(i) lapse-only coefficient c_pp(k) = DeltaE/(V eps^2); ratio to k^4")
for M in [0.1, 0.3, 1.0]:
    row = []
    for k in [0.4 * M, 0.2 * M, 0.1 * M, 0.05 * M]:
        pert, sea, t = second_order_density(M, k, 1, 0, pxg, S, W)
        row.append("k=%.4f c/k^4=%.6f" % (k, (pert + sea) / k ** 4))
    print("  M=%.2f  " % M + " | ".join(row))
sys.stdout.flush()

print("\n(ii) k^2 coefficients versus M")
Ms = np.array([0.05, 0.075, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5])
res = {s: {n: [] for n in ['pp', 'pq', 'qq', 'tot']} for s in ['mean', 'avgf']}
tl = []
for M in Ms:
    _, _, t = second_order_density(M, 0.0, 1, 0, pxg, S, W)
    tl.append(t)
    for scheme in ['mean', 'avgf']:
        a0, K = run(M, scheme, Nx, Nt, 0.02 * M)
        for n in res[scheme]:
            res[scheme][n].append(K[n])
    print("  M=%.3f t=%.7f | mean: K_tot=%.7f K_pq=%.7f K_qq=%.7f | avgf: K_tot=%.7f K_pq=%.7f K_qq=%.7f | K_pp=%.1e"
          % (M, t, res['mean']['tot'][-1], res['mean']['pq'][-1], res['mean']['qq'][-1],
             res['avgf']['tot'][-1], res['avgf']['pq'][-1], res['avgf']['qq'][-1], res['mean']['pp'][-1]))
    sys.stdout.flush()
tl = np.array(tl)
print("\n(iii) check K_tot(mean) - K_tot(avgf) = -t/2 :")
print("   max |diff - (-t/2)| =", np.max(np.abs(np.array(res['mean']['tot']) - np.array(res['avgf']['tot']) + tl / 2)))

print("\n(iv) fit K(M) = c0 + c1 M^2 + cL M^2 ln M + c2 M^4 + c3 M^4 ln M ; prediction for cL:")
pred = {'tot': 1 / (3 * np.pi ** 2), 'pq': 1 / (3 * np.pi ** 2), 'qq': -1 / (3 * np.pi ** 2), 'pp': 0.0}
X = np.vstack([np.ones_like(Ms), Ms ** 2, Ms ** 2 * np.log(Ms), Ms ** 4, Ms ** 4 * np.log(Ms)]).T
for scheme in ['mean', 'avgf']:
    for n in ['tot', 'pq', 'qq']:
        y = np.array(res[scheme][n])
        sol, *_ = np.linalg.lstsq(X, y, rcond=None)
        # robustness: drop the largest mass
        sol2, *_ = np.linalg.lstsq(X[:-1], y[:-1], rcond=None)
        print("  %-4s %-3s : c0=%.6f  cL=%.5f (without M=0.5: %.5f)  predicted cL=%+.5f"
              % (scheme, n, sol[0], sol[2], sol2[2], pred[n]))
