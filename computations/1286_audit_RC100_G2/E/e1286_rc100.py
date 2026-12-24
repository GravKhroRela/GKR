"""1286 — RC100 (Nestor Shachar et al. 2023, table 3) et loi GKR.
Entrée : CSV z,Re,fDM,efDM,Vc transcrit de la table 3 (non fourni ici : données).
Usage : python e1286_rc100.py rc100_table3.csv
"""
import sys, numpy as np, pandas as pd
from scipy.optimize import brentq, minimize_scalar
T = pd.read_csv(sys.argv[1]); k = 1e6 / 3.0857e19
T["gobs"] = T.Vc**2 / T.Re * k; T["gb"] = (1 - T.fDM) * T.gobs
def g_gkr(gb, a):
    f = lambda g: (g - gb) * (2*g - gb)**2 - a*gb*(4*g - 3*gb); return brentq(f, gb*(1+1e-14), gb + a)
a00 = 2.998e8 * 69.9e3 / 3.0857e22 / 6; T["a0z"] = a00 * np.sqrt(0.3*(1+T.z)**3 + 0.7)
for lab, a in [("a0 constant", np.full(len(T), a00)), ("cH(z)/6", T.a0z.values)]:
    fp = np.array([1 - gb/g_gkr(gb, aa) for gb, aa in zip(T.gb, a)])
    print(lab, "fDM prédit médian %.2f, chi2 %.0f" % (np.median(fp), np.sum(((T.fDM - fp)/T.efDM)**2)))
T["exces"] = T.fDM * T.gobs
for lo, hi in [(0.6, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 2.6)]:
    s = T[(T.z >= lo) & (T.z < hi)]
    print("z=%.2f excès médian %.2f e-10" % (s.z.median(), s.exces.median()/1e-10))
