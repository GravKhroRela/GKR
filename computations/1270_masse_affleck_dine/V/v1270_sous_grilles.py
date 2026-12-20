# v1270_sous_grilles.py -- plages de m_pred par c_H fixe (grille principale, hors exclusion 10 %)
import math, json, numpy as np
G = json.load(open('/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_grille.json'))
v_rcs = G["rcs"]; v_res = G["res"]
v_out = '/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_sous_grilles_out.txt'
P = math.pi/3; v_half = 0.025*P
def v_keep(th):
    x = th % P
    return min(x, P - x, abs(x - P/2)) >= v_half
L = []
for cH in ["1.0", "3.0", "10.0"]:
    m_all = []; m_ex = []; mn_ex = []
    for A in ["0.1", "0.3", "1.0"]:
        for r in v_res[f"{cH}_{A}"]:
            m = v_rcs/r[1]; m_all.append(m)
            if v_keep(r[0]):
                m_ex.append(m); mn_ex.append(v_rcs/(r[1]*r[2]))
    m_all = np.array(m_all); m_ex = np.array(m_ex); mn_ex = np.array(mn_ex)
    fr = np.mean((m_ex >= 2) & (m_ex <= 3.4))
    L.append(f"c_H={cH:>4s}, A in [0.1,1] : toutes phases {m_all.min():.3f}-{m_all.max():.3f} eV (rapport {m_all.max()/m_all.min():.2f}) ; "
             f"hors excl. {m_ex.min():.3f}-{m_ex.max():.3f} (rapport {m_ex.max()/m_ex.min():.2f}), mediane {np.median(m_ex):.3f}, "
             f"fraction dans 2-3.4 eV {fr:.2f} ; charge nette seule : {mn_ex.min():.1f}-{mn_ex.max():.0f} eV")
open(v_out, "w").write("\n".join(L) + "\n"); print("\n".join(L))
