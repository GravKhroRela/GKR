"""1120 V -- variant of v1120_sparc.py: inner = rising part R < R_turn (Vobs first reaches 0.9 max),
outer = R >= R_turn; point-weighted means (closer to Chae 2022's split); Ud = 0.5, Ub = 0.7."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1120/V")
import numpy as np
exec(open("/home/claude/gkr/dossier_1120/V/v1120_sparc.py").read().split("P(\"\\nvertical residual")[0])
out.clear()
Rt = np.zeros_like(R)
for nm in set(nms):
    k = np.where(nms == nm)[0]; v = Vo[k]
    Rt[k] = R[k][np.argmax(v >= 0.9 * v.max())]
for Ud, gasfac in ((0.5, 1.0), (0.5, 0.0), (0.6, 1.0)):
    gbar = (Ud * Vd * np.abs(Vd) + 0.7 * Vb**2 + Vg * np.abs(Vg)) / R
    ok = (gbar > 0) & (Vo > 0) & (eV / np.maximum(Vo, 1e-9) < 0.1)
    dobs = np.log10(Vo**2 / R / law(np.maximum(gbar, 1e-30)))
    dA = 0.7 * delta_sheet(np.maximum(gbar, 1e-30), Ud * SBd + gasfac * Sg)
    for lab, sel in (("all", ok), ("no bulge", ok & (hasB == 0)), ("bulge", ok & (hasB == 1))):
        a = sel & (R < Rt); b = sel & (R >= Rt)
        P(f"Ud={Ud} gas x{gasfac:g} {lab:9s}: N_in={a.sum():4d} N_out={b.sum():4d} | obs <d>_in={dobs[a].mean():+.3f}+-{dobs[a].std()/np.sqrt(a.sum()):.3f}"
          f" <d>_out={dobs[b].mean():+.3f}+-{dobs[b].std()/np.sqrt(b.sum()):.3f} in-out={dobs[a].mean()-dobs[b].mean():+.3f}"
          f" | pred(A) in={dA[a].mean():+.3f} out={dA[b].mean():+.3f} in-out={dA[a].mean()-dA[b].mean():+.3f}"
          f" | median obs in-out={np.median(dobs[a])-np.median(dobs[b]):+.3f}")
open("out_sparc_turn.txt", "w").write("\n".join(out) + "\n")
