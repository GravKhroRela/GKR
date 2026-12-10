"""1120 V -- gas-rich SPARC discs (f_gas>0.6, no bulge), where Upsilon_d cannot absorb (A):
rising-part split as v1120_sparc_turn.py; gas Sigma x1 (exponential, upper) and x0 (lower bound)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1120/V")
import numpy as np
exec(open("/home/claude/gkr/dossier_1120/V/v1120_sparc.py").read().split("P(\"\\nvertical residual")[0])
out.clear()
Rt = np.zeros_like(R)
for nm in set(nms):
    k = np.where(nms == nm)[0]; v = Vo[k]; Rt[k] = R[k][np.argmax(v >= 0.9 * v.max())]
for Ud in (0.3, 0.5, 0.7):
  gbar = (Ud * Vd * np.abs(Vd) + 0.7 * Vb**2 + Vg * np.abs(Vg)) / R
  ok = (gbar > 0) & (Vo > 0) & (eV / np.maximum(Vo, 1e-9) < 0.1) & (hasB == 0) & (fgas > 0.6)
  dobs = np.log10(Vo**2 / R / law(np.maximum(gbar, 1e-30)))
  for gasfac in (1.0, 0.5, 0.0):
    dA = 0.65 * delta_sheet(np.maximum(gbar, 1e-30), Ud * SBd + gasfac * Sg)
    a = ok & (R < Rt); b = ok & (R >= Rt)
    P(f"gas-rich no-bulge Ud={Ud} gas x{gasfac:g} c=0.65: Ngal={len(set(nms[ok]))} N_in={a.sum()} N_out={b.sum()} | obs in-out={dobs[a].mean()-dobs[b].mean():+.3f}"
      f" (+-{np.hypot(dobs[a].std()/np.sqrt(a.sum()), dobs[b].std()/np.sqrt(b.sum())):.3f}) | pred(A) in-out={dA[a].mean()-dA[b].mean():+.3f}"
      f" | obs-(A): in-out={(dobs-dA)[a].mean()-(dobs-dA)[b].mean():+.3f}")
open("out_sparc_gasrich.txt", "w").write("\n".join(out) + "\n")
