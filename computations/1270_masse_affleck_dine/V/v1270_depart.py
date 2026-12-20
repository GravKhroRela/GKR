# v1270_depart.py -- sensibilite a la condition de depart.
# Constat (v1270_convergence) : en ere radiative, une perturbation radiale autour de la solution de suivi
# R ~ t^(-1/4) ne s'amortit pas en valeur relative (equation d'Euler t^2 d'' + (3/2) t d' + 2 c_H d = 0 ->
# d ~ t^(-1/4 +- i w) : meme decroissance que R). Le depart "R^8 = c_H H^2 M^6/10, R' = 0" injecte donc une
# oscillation relative permanente dont la phase depend de h_i. On mesure l'effet sur K (mediane sur 24 phases).
import math, numpy as np
exec(open('/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_core.py').read())
v_out = '/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_depart_out.txt'
v_rcs = v_rhoc_over_s_eV()
v_ths = [(k + 0.5)*(math.pi/3)/24 for k in range(24)]
v_his = [10, 14, 20, 30, 42, 60, 85, 120, 170, 240, 340]
L = ["K median sur 24 phases (m_pred median en eV) selon h_i ; 'att' = solution de suivi exacte, 'prot' = R^8=c_H h^2/10, R'=0"]
for cH, A in [(1.0, 0.3), (3.0, 0.3), (10.0, 0.3), (10.0, 1.0)]:
    for mode in ["attracteur", "protocole"]:
        Ks = []
        for hi in v_his:
            K = np.array([v_run(cH, A, th, hi=hi, tend=300, mode=mode)["K"] for th in v_ths])
            Ks.append(np.median(K))
        Ks = np.array(Ks)
        L.append(f"c_H={cH:4.0f} A={A:3.1f} {mode[:4]:4s} : " + " ".join(f"{k:.4f}" for k in Ks) +
                 f"  | min {Ks.min():.4f} max {Ks.max():.4f} rapport {Ks.max()/Ks.min():.3f} ; m {v_rcs/Ks.max():.2f}-{v_rcs/Ks.min():.2f} eV")
L.insert(1, "h_i = " + " ".join(str(h) for h in v_his))
open(v_out, "w").write("\n".join(L) + "\n")
print("\n".join(L))
