"""V1089: T1/T2 chi2 tables with full covariance; T3 instability scale."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import warnings; warnings.filterwarnings("ignore")
from v1089_core import *

R, y, err, C = load_data()
nr = R.shape[1]
Rf = R.ravel()
idxA = [k for k in range(4 * nr) if Rf[k] < 0.3]
idxB = [k for k in range(4 * nr) if 0.3 <= Rf[k] < 1.0]
idxAB = sorted(idxA + idxB)
print("nA, nB =", len(idxA), len(idxB))

configs = [("M1 loi seule", 1, "main"), ("M2 R_H=inf", 2, "main"), ("M2b R_H=inf (r_ex R200)", 2, "r200"),
           ("M3 R_H=2.2", 3, "main"), ("M3b R_H=2.2 (Delta from R200 r_ex)", 3, "r200")]
out = {}
lines = []
for dlm in (0.0, -0.1, +0.1):
    for name, mid, rs in configs:
        pred = np.zeros(4 * nr)
        for b in range(4):
            mdl = build(mid, b, dlm, rs)
            pred[b * nr:(b + 1) * nr] = [esd(mdl, r * MPC) / SIG_UNIT for r in R[b]]
        res = y.ravel() - pred
        tot = {k: chi2(res, C, idx) for k, idx in (("A", idxA), ("B", idxB), ("AB", idxAB))}
        per = {}
        for b in range(4):
            for k, idx in (("A", idxA), ("B", idxB), ("AB", idxAB)):
                per[(b, k)] = chi2(res, C, [i for i in idx if b * nr <= i < (b + 1) * nr])
        out[(dlm, name)] = (tot, per, pred)
        s = f"dlogM={dlm:+.1f} | {name:34s} | A {tot['A']:7.2f} B {tot['B']:7.2f} A+B {tot['AB']:7.2f} | per-bin A: " + \
            " ".join(f"{per[(b,'A')]:6.2f}" for b in range(4)) + " | B: " + " ".join(f"{per[(b,'B')]:6.2f}" for b in range(4))
        print(s); lines.append(s)

print("\nT2: Delta chi2 (finite - infinite)")
for dlm in (0.0, -0.1, +0.1):
    for fin, inf in (("M3 R_H=2.2", "M2 R_H=inf"), ("M3b R_H=2.2 (Delta from R200 r_ex)", "M2b R_H=inf (r_ex R200)"),
                     ("M3 R_H=2.2", "M2b R_H=inf (r_ex R200)")):
        a = out[(dlm, fin)][0]; b = out[(dlm, inf)][0]
        print(f"dlogM={dlm:+.1f} {fin} - {inf}: dA={a['A']-b['A']:+.2f} dB={a['B']-b['B']:+.2f} dAB={a['AB']-b['AB']:+.2f}")

# model / data ratios at a few radii (nominal mass)
print("\nPred/data ratios (nominal), bins 1-4, R index 0..11")
for name in ("M1 loi seule", "M2 R_H=inf", "M3 R_H=2.2"):
    p = out[(0.0, name)][2].reshape(4, nr)
    for b in range(4):
        print(name, b + 1, " ".join(f"{p[b,i]:.2f}" for i in range(12)))
for b in range(4):
    print("data", b + 1, " ".join(f"{y[b,i]:.2f}" for i in range(12)), "| err", " ".join(f"{np.sqrt(C[b*nr+i,b*nr+i]):.2f}" for i in range(12)))

# auxiliary quantities
print("\nAux: M_c,dom (R_H inf, main), Delta/a0, M_gal")
for b in range(4):
    Mg = 10 ** LOGM[b] * MSUN
    Mc = law_charge_at(Mg, REX_INF[b] * KPC)
    print(f"bin{b+1}: logMgal={LOGM[b]} logMc={np.log10(Mc/MSUN):.3f} Delta/a0={G*Mc/(2*RH**2)/A0:.4f}")

# T3: lambda_J = 2 pi R_H sqrt(sqrt(kappa)-1); unstable for lambda > lambda_J
print("\nT3")
for b in range(4):
    Mg = 10 ** LOGM[b] * MSUN
    rows = []
    for rlab, r in (("r_ex_fin", REX_FIN[b]), ("r_ex_inf", REX_INF[b]), ("r_w", RW[b])):
        q0 = q_of_gb(G * Mg / (r * KPC) ** 2)
        k = kappa(q0)
        lam = 2 * np.pi * RH * np.sqrt(np.sqrt(k) - 1) / KPC
        rows.append(f"{rlab}={r}kpc q0/a0={q0/A0:.4f} kappa={k:.4f} lamJ={lam:.0f}kpc")
    print(f"bin{b+1} 2r_w={2*RW[b]} kpc | " + " | ".join(rows))
