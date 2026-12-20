# v1270_cH_balayage.py -- dependance en c_H (hors grille du protocole, a titre d'information) et loi d'echelle
import math, numpy as np
exec(open('/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_core.py').read())
v_out = '/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_cH_balayage_out.txt'
v_rcs = v_rhoc_over_s_eV()
v_ths = [(k + 0.5)*(math.pi/3)/24 for k in range(24)]
L = ["c_H   A   | K med  min  max | m_pred med  min  max (eV) | fraction des phases avec 2<=m<=3.4"]
v_tab = {}
for cH in [1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]:
    for A in [0.1, 0.3, 1.0]:
        K = np.array([v_run(cH, A, th, hi=max(100.0, 30*math.sqrt(cH)), tend=400)["K"] for th in v_ths])
        m = v_rcs/K
        fr = np.mean((m >= 2) & (m <= 3.4))
        v_tab[(cH, A)] = np.median(K)
        L.append(f"{cH:5.1f} {A:4.1f} | {np.median(K):.4f} {K.min():.4f} {K.max():.4f} | {np.median(m):.3f} {m.min():.3f} {m.max():.3f} | {fr:.2f}")
L.append("")
for A in [0.1, 0.3, 1.0]:
    x = np.log([c for c in [1, 2, 3, 5, 7, 10]]); y = np.log([v_tab[(float(c), A)] for c in [1, 2, 3, 5, 7, 10]])
    p = np.polyfit(x, y, 1)
    L.append(f"A={A}: ajustement K ~ c_H^{p[0]:.3f} sur c_H in [1,10]  (reference attracteur seul : 1/4)")
open(v_out, "w").write("\n".join(L) + "\n")
print("\n".join(L))
