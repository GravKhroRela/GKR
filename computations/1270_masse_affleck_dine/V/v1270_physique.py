# v1270_physique.py -- grandeurs 3, 5, 6 : rho_c/s, M_UV = M_Pl, g_*, T_osc, formule "0,38 N_q",
# rho_Psi/rho_rad a l'oscillation, suppression des termes non quadratiques aujourd'hui, c_H hors grille
import math, json, numpy as np
exec(open('/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_core.py').read())
v_out = '/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_physique_out.txt'
G = json.load(open('/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_grille.json'))
v_rcs = G["rcs"]; v_res = G["res"]
L = []
v_MPr = 2.435e18; v_MPl = 1.221e19
L.append(f"(3) rho_c/s = {v_rcs:.4f} eV (g_s0=3.909) ; avec g_s0=3.931 (N_eff=3.044) : {v_rhoc_over_s_eV(3.931):.4f} eV")
L.append(f"    => K requis : 0.4373 eV/m  -> m=2 : {v_rcs/2:.4f} ; 2.5 : {v_rcs/2.5:.4f} ; 3 : {v_rcs/3:.4f} ; 3.4 : {v_rcs/3.4:.4f}")
L.append("")
# (5) M_UV = M_Pl
f = (v_MPl/v_MPr)**1.5
allK = np.array([r[1] for rows in v_res.values() for r in rows])
L.append(f"(5a) M_UV = M_Pl = 1.221e19 GeV : facteur (M_Pl/M_Pl,red)^(3/2) = {f:.3f} ; m_pred divise par {f:.3f}")
L.append(f"     plage grille : {v_rcs/allK.max()/f:.3f} - {v_rcs/allK.min()/f:.3f} eV ; mediane {np.median(v_rcs/allK)/f:.3f} eV")
L.append("     M_UV requis (en M_Pl,red) pour m = 2 / 2.5 / 3 / 3.4 eV, par (c_H, A), mediane en theta :")
for key, rows in v_res.items():
    Km = np.median([r[1] for r in rows])
    Ms = [((v_rcs/mm)/Km)**(2/3) for mm in (2, 2.5, 3, 3.4)]
    L.append(f"       {key:9s} K_med={Km:.4f} : " + " / ".join(f"{x:.2f}" for x in Ms))
# (5b) g_*
L.append("")
L.append("(5b) g_* : la dynamique adimensionnee ne depend pas de g ; K = (...)/C_g, C_g ~ g_s g^(-3/4) -> m ~ g^(1/4) si g=g_s")
for g in [106.75, 120.0, 228.75]:
    L.append(f"     g_* = {g:7.2f} : C_g = {v_Cg(g):.4f} ; m/m(106.75) = {v_Cg(g)/v_Cg(106.75):.4f}")
# (6) T_osc
L.append("")
def v_T_of_H(H, g=106.75):   # GeV
    return (90.0/(math.pi**2*g))**0.25*math.sqrt(v_MPr*H)
L.append("(6a) T_osc (3H = m, g=106.75) :")
for m in [1.0, 2.0, 2.5, 3.0, 3.4]:
    H = m*1e-9/3
    L.append(f"     m = {m:.1f} eV : T(3H=m) = {v_T_of_H(H)/1e3:.2f} TeV ; T(H=m) = {v_T_of_H(m*1e-9)/1e3:.2f} TeV")
# (6b) formule de l'article
L.append("")
L.append("(6b) formule n/s ~ 0.38 N_q (M/M_Pl,red)^(3/2), N_q = 0.13-0.38 -> n/s = 0.049-0.144 (m = 3.0-8.9 eV)")
L.append("     Reecriture exacte (V) : K = 3 N_q (c_H/10)^(1/4) / C_g avec N_q = n a^3 / (m |Psi_att(H=m/3)|^2 a_osc^3), |Psi_att|^8 = c_H H^2 M^6/10")
L.append(f"     -> coefficient 3/C_g = {3/v_Cg():.4f} (c_H=10) ; 3 (0.1)^(1/4)/C_g = {3*0.1**0.25/v_Cg():.4f} (c_H=1) ; 3 (0.3)^(1/4)/C_g = {3*0.3**0.25/v_Cg():.4f} (c_H=3)")
L.append("     N_q implicite (nombre de quanta, pas charge) et eps median par (c_H, A) :")
for key, rows in v_res.items():
    cH = float(key.split("_")[0])
    K = np.array([r[1] for r in rows]); e = np.array([r[2] for r in rows])
    Nq = K*v_Cg()/(3*(cH/10)**0.25)
    Nq38 = K/0.38
    L.append(f"       {key:9s} N_q(def V) med {np.median(Nq):.3f} [{Nq.min():.3f}-{Nq.max():.3f}] ; K/0.38 med {np.median(Nq38):.3f} ; eps med {np.median(e):.3f} ; 0.38*eps_med = {0.38*np.median(e):.4f} vs K_med {np.median(K):.4f}")
# rho_Psi / rho_rad a 3H=m et amplitude a l'oscillation
L.append("")
L.append("(6c) rho_Psi/rho_rad a 3H = m (M = M_Pl,red) = 3 rho~ (m/M_Pl,red)^(1/2) ; rho~ = rho/(m^2 R*^2)")
for cH, A in [(1.0, 0.3), (3.0, 0.3), (10.0, 0.3)]:
    th = 0.3
    t0, y0 = v_init(cH, A, th, 100.0)
    sol = solve_ivp(v_rhs_factory(cH, A), (t0, 1.5), y0, method="LSODA", rtol=1e-10, atol=1e-13, t_eval=[1.5])
    t = 1.5; y = sol.y[:, -1]
    v = complex(y[0], y[1]); vp = complex(y[2], y[3])
    u = v*t**-0.75; up = (vp - 0.75*v/t)*t**-0.75
    h2 = 0.25/t**2
    rho = 0.5*abs(up)**2 + 0.5*(1 - cH*h2)*abs(u)**2 + abs(u)**10 + (A/3)*(u**6).real
    for m in (2.5, 3.0):
        L.append(f"     c_H={cH:4.0f} A=0.3 m={m} eV : |u|={abs(u):.3f}, rho~={rho:.3f}, rho_Psi/rho_rad = {3*rho*math.sqrt(m*1e-9/v_MPr):.2e}")
# aujourd'hui
L.append("")
v_hbarc = 1.973269804e-5
s0_eV3 = v_s0_cm3()*v_hbarc**3
for m, K in [(2.5, v_rcs/2.5), (3.0, v_rcs/3.0)]:
    R2 = K*s0_eV3/m            # <|Psi|^2> ~ n/m aujourd'hui (eV^2)
    M = v_MPr*1e9
    L.append(f"(6d) aujourd'hui m={m} eV : |Psi|^2 ~ {R2:.2e} eV^2 ; |Psi|^8/(m^2 M^6) = {R2**4/(m**2*M**6):.1e} ; A|Psi|^4/(m M^3) = {R2**2/(m*M**3):.1e} (A=1)")
open(v_out, "w").write("\n".join(L) + "\n")
print("\n".join(L))
