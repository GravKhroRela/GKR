# v1270_grille.py -- grille principale (c_H, A, theta0), h_i = 100, tau_end = 400, LSODA rtol 1e-10
import math, json, numpy as np
exec(open('/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_core.py').read())
v_out = '/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_grille_out.txt'
v_json = '/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_grille.json'
v_cHs = [1.0, 3.0, 10.0]; v_As = [0.1, 0.3, 1.0]
v_nth = 48
v_ths = [(k + 0.5)*(math.pi/3)/v_nth for k in range(v_nth)]   # milieu de cellules, periode pi/3
v_rcs = v_rhoc_over_s_eV()
v_res = {}
for cH in v_cHs:
    for A in v_As:
        rows = []
        for th in v_ths:
            r = v_run(cH, A, th, hi=100.0, tend=400.0, method="LSODA", rtol=1e-10, atol=1e-13)
            rows.append([th, r["K"], r["eps"], r["Qsigned"], r["drift_N"], r["drift_rho"], r["K_urepere"]])
        v_res[f"{cH}_{A}"] = rows
json.dump({"rcs": v_rcs, "ths": v_ths, "res": v_res}, open(v_json, "w"))

# --- exclusion autour des phases de couple nul : theta = 0 et pi/6 (mod pi/3); mesure totale 10 % ---
def v_dist0(th):
    P = math.pi/3
    d = min(th % P, P - th % P, abs(th % P - P/2))
    return d
v_half = 0.025*(math.pi/3)     # +-2,5 % de la periode autour de chacun des 2 zeros -> 10 % au total
L = []
L.append(f"rho_c/s (Planck 2018, Omega_c h^2=0.120, T0=2.7255 K, g_s0=3.909) = {v_rcs:.5f} eV ; s0 = {v_s0_cm3():.2f} cm^-3 ; C_g(106.75) = {v_Cg():.4f}")
L.append(f"grille : h_i=100, tau_end=400, LSODA rtol=1e-10 atol=1e-13, {v_nth} phases ; exclusion |theta - theta_zero| < {v_half:.4f} rad (10 % de mesure)")
L.append("")
L.append("c_H  A    | K=n/s : med   min   max  | eps : med   min   max  | m_pred(eV) med  min  max | m_net(eV) med min max (hors excl.) | max derive N, rho")
allm = []; allm_ex = []
for cH in v_cHs:
    for A in v_As:
        a = np.array(v_res[f"{cH}_{A}"])
        K = a[:,1]; e = a[:,2]
        keep = np.array([v_dist0(t) >= v_half for t in a[:,0]])
        m = v_rcs/K
        mn = v_rcs/(K*e)
        allm += list(m); allm_ex += list(m[keep])
        L.append(f"{cH:4.0f} {A:4.1f} | {np.median(K):.4f} {K.min():.4f} {K.max():.4f} | {np.median(e):.4f} {e.min():.4f} {e.max():.4f} | "
                 f"{np.median(m):.3f} {m.min():.3f} {m.max():.3f} | {np.median(mn[keep]):.2f} {mn[keep].min():.2f} {mn[keep].max():.2f} | {a[:,4].max():.1e} {a[:,5].max():.1e}")
allm = np.array(allm); allm_ex = np.array(allm_ex)
L.append("")
L.append(f"toute la grille : m_pred min {allm.min():.3f} max {allm.max():.3f} eV, rapport {allm.max()/allm.min():.3f}, mediane {np.median(allm):.3f}")
L.append(f"hors exclusion : m_pred min {allm_ex.min():.3f} max {allm_ex.max():.3f} eV, rapport {allm_ex.max()/allm_ex.min():.3f}")
L.append("")
L.append("detail par theta (c_H=10, A=1 et c_H=1, A=0.1) : theta, K, eps signe")
for key in ["10.0_1.0", "1.0_0.1"]:
    a = np.array(v_res[key])
    L.append(key + " : " + " ; ".join(f"{t:.3f}:{k:.4f}/{q:+.3f}" for t,k,_,q,_,_,_ in a[::4]))
L.append("")
L.append("controle repere u vs repere v (K_u/K_v - 1), max sur la grille : " +
         f"{max(abs(r[6]/r[1]-1) for rows in v_res.values() for r in rows):.2e}")
open(v_out, "w").write("\n".join(L) + "\n")
print("\n".join(L))
