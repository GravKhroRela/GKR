# v1270_convergence.py -- controles : depart h_i, mode initial, fin d'integration, tolerances, integrateur,
# et rho a^3 moyenne sur une periode (critere du protocole, 1e-3)
import math, numpy as np
exec(open('/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_core.py').read())
v_out = '/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_convergence_out.txt'
L = []
v_cases = [(1.0, 0.1), (1.0, 1.0), (10.0, 0.1), (10.0, 1.0), (3.0, 0.3)]
v_th6 = [(k + 0.5)*(math.pi/3)/6 for k in range(6)]
v_ref = {}
for cH, A in v_cases:
    for th in v_th6:
        v_ref[(cH, A, th)] = v_run(cH, A, th, hi=100, tend=400, method="LSODA", rtol=1e-10, atol=1e-13)

def v_cmp(label, **kw):
    dK = []; de = []
    for cH, A in v_cases:
        for th in v_th6:
            r0 = v_ref[(cH, A, th)]
            r = v_run(cH, A, th, **kw)
            dK.append(abs(r["K"]/r0["K"] - 1)); de.append(abs(r["Qsigned"] - r0["Qsigned"]))
    L.append(f"{label:45s} max|dK/K| = {max(dK):.2e}   max|d eps| = {max(de):.2e}")

L.append("Reference : h_i=100, tau_end=400, LSODA rtol 1e-10 ; 5 couples (c_H,A) x 6 phases")
v_cmp("tolerance rtol=1e-8, atol=1e-11", hi=100, tend=400, rtol=1e-8, atol=1e-11)
v_cmp("tolerance rtol=1e-12, atol=1e-15", hi=100, tend=400, rtol=1e-12, atol=1e-15)
v_cmp("integrateur Radau rtol=1e-10", hi=100, tend=400, method="Radau", rtol=1e-10, atol=1e-13)
v_cmp("integrateur DOP853 rtol=1e-11", hi=100, tend=400, method="DOP853", rtol=1e-11, atol=1e-14)
v_cmp("fin tau_end=100", hi=100, tend=100)
v_cmp("fin tau_end=1600", hi=100, tend=1600)
v_cmp("depart h_i=300 (attracteur)", hi=300, tend=400)
v_cmp("depart h_i=30 (attracteur)", hi=30, tend=400)
v_cmp("depart h_i=100, R^8=c_H h^2/10, R'=0", hi=100, tend=400, mode="protocole")
v_cmp("depart h_i=30, R^8=c_H h^2/10, R'=0", hi=30, tend=400, mode="protocole")
v_cmp("depart h_i=10 (attracteur)", hi=10, tend=400)

# effet du depart sur la DISTRIBUTION en theta (48 phases) pour les cas sensibles
L.append("")
L.append("Distribution sur 48 phases selon h_i (K med/min/max) :")
v_ths = [(k + 0.5)*(math.pi/3)/48 for k in range(48)]
for cH, A in [(10.0, 1.0), (1.0, 1.0), (3.0, 1.0)]:
    for hi in [30, 100, 300]:
        K = np.array([v_run(cH, A, th, hi=hi, tend=400)["K"] for th in v_ths])
        L.append(f"  c_H={cH:4.0f} A={A:3.1f} h_i={hi:4d} : K med {np.median(K):.4f} min {K.min():.4f} max {K.max():.4f}")

# rho a^3 moyenne sur une periode (repere physique u), a tau ~ 200, 400, 800
L.append("")
L.append("rho a^3 moyenne sur une periode (repere u, terme c_H H^2 garde) : derive relative entre tau=200, 400, 800")
for cH, A in v_cases:
    th = v_th6[1]
    t0, y0 = v_init(cH, A, th, 100.0)
    sol = solve_ivp(v_rhs_factory(cH, A), (t0, 820), y0, method="LSODA", rtol=1e-10, atol=1e-13, dense_output=True)
    avg = []
    for tc in [200.0, 400.0, 800.0]:
        tt = np.linspace(tc, tc + 2*math.pi, 801)
        rr = [v_obs(t, sol.sol(t), cH, A)[2] for t in tt]
        avg.append(np.trapezoid(rr, tt)/(2*math.pi))
    L.append(f"  c_H={cH:4.0f} A={A:3.1f} : <rho a^3> = {avg[0]:.6f} {avg[1]:.6f} {avg[2]:.6f} ; derives {abs(avg[1]/avg[0]-1):.1e} {abs(avg[2]/avg[1]-1):.1e}")
open(v_out, "w").write("\n".join(L) + "\n")
print("\n".join(L))
