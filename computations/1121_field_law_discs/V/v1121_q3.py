"""1121 V -- Q3: central dynamical surface density.
Theory (D): Sigma_D^0 = Sigma_M S(Sigma_b^0/Sigma_M), S(Y) = int_0^Y nu (axis theorem, see RAPPORT).
Data (I): Toomre-type estimator Sigma_T = (1/2piG) int V^2/R^2 dR (as used by Lelli et al. 2016) computed on
V_obs, on the local law and on the exact (calibrated) law, at the same radii and with the same extrapolations
(V ∝ R inside the first point, V constant beyond the last)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1121/V")
import numpy as np
from v1121_core import *
from v1121_q4 import gals, delta_cal
out = []
def P(s=""): print(s, flush=True); out.append(s)
def sigT(R, V2):
    I = V2[0] / R[0] + np.trapezoid(V2 / R ** 2, R) + V2[-1] / R[-1]
    return I / (2 * np.pi * G) / PC2
rows = []
for g in gals:
    R = g["R"]; ok = g["Vo"] > 0
    if ok.sum() < 5: continue
    R = R[ok]
    Vb2 = (0.5 * g["Vd"] * np.abs(g["Vd"]) + 0.7 * g["Vb"] ** 2 + g["Vg"] * np.abs(g["Vg"]))[ok]
    gb = np.maximum(Vb2 / R, 1e-30)
    Sig = (0.5 * g["SBd"] + g["SgA"])[ok]
    gl = law(gb); ge = gl * 10 ** delta_cal(gb, Sig, R / g["Rd"])
    sO = sigT(R, g["Vo"][ok] ** 2); sL = sigT(R, gl * R); sE = sigT(R, ge * R); sB = sigT(R, np.maximum(Vb2, 0))
    Sb0 = 0.5 * g["SB0"] + g["SgA"][ok][0]
    rows.append((g["name"], g["hasB"], Sb0, sB, sO, sL, sE, R[0] / g["Rd"]))
hb = np.array([r[1] for r in rows]); Sb0 = np.array([r[2] for r in rows]); sB, sO, sL, sE, r1 = (np.array([r[i] for r in rows]) for i in (3, 4, 5, 6, 7))
P(f"{len(rows)} galaxies (Ud=0.5, Ub=0.7)")
P(f"  log(Sigma_T,exact / Sigma_T,local): median {np.median(np.log10(sE/sL)):+.3f} (16-84 {np.percentile(np.log10(sE/sL),16):+.3f}..{np.percentile(np.log10(sE/sL),84):+.3f})  [prediction of the field law]")
d_obs = np.log10(sO / sL); d_pred = np.log10(sE / sL)
for lab, m in (("all", np.ones(len(rows), bool)), ("no bulge", ~hb), ("bulge", hb), ("no bulge, first point < 0.3 Rd", (~hb) & (r1 < 0.3))):
    P(f"  {lab:32s} N={m.sum():3d}: log(Sigma_T,obs/Sigma_T,local) median {np.median(d_obs[m]):+.3f} mean {d_obs[m].mean():+.3f}+-{d_obs[m].std()/np.sqrt(m.sum()):.3f} ;"
      f" predicted (exact) median {np.median(d_pred[m]):+.3f} ; corr(obs,pred) {np.corrcoef(d_obs[m], d_pred[m])[0,1]:+.2f} ;"
      f" scatter obs about local {d_obs[m].std():.3f}, about exact {(d_obs[m]-d_pred[m]).std():.3f}")
# relation with the axis-theorem curve (no bulge), using Sigma_b0 from SPARC central SB
m = ~hb
S_ax = np.array([SIG_M * S_central(s / SIG_M) for s in Sb0])
P(f"  no bulge: log(Sigma_T,obs / Sigma_M S(Sigma_b0/Sigma_M)) median {np.median(np.log10(sO[m]/S_ax[m])):+.3f}, scatter {np.log10(sO[m]/S_ax[m]).std():.3f}"
  f" ; same for local model {np.median(np.log10(sL[m]/S_ax[m])):+.3f}, exact model {np.median(np.log10(sE[m]/S_ax[m])):+.3f}")
P("   (Milgrom 2016: Sigma_T/Sigma_D ~ 0.75-1 for thin discs, i.e. -0.12..0 dex expected for the exact law)")
for lo, hi in ((0, 30), (30, 100), (100, 300), (300, 3000)):
    k = m & (Sb0 >= lo) & (Sb0 < hi)
    if k.sum() >= 3:
        P(f"   Sigma_b0 in [{lo},{hi}) N={k.sum():2d}: log Sigma_T obs {np.median(np.log10(sO[k])):.2f} | local {np.median(np.log10(sL[k])):.2f} | exact {np.median(np.log10(sE[k])):.2f} | axis S {np.median(np.log10(S_ax[k])):.2f}")
open("/home/claude/gkr/dossier_1121/V/out_q3.txt", "w").write("\n".join(out) + "\n")
