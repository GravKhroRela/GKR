# v1270_depart2.py -- variante intermediaire : R^8 = c_H h^2/10 (sans le terme 1/4 ni A, m), mais vitesse de suivi R' = -R/(4 tau)
import math, numpy as np
exec(open('/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_core.py').read())
v_out = '/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_depart2_out.txt'
def v_init2(cH, A, th0, hi):
    tau = 0.5/hi
    R = (cH*hi*hi/10.0)**0.125; Rp = -R/(4*tau)
    e = complex(math.cos(th0), math.sin(th0)); u = R*e; up = Rp*e
    v = u*tau**0.75; vp = up*tau**0.75 + 0.75*u*tau**(-0.25)
    return tau, [v.real, v.imag, vp.real, vp.imag]
v_ths = [(k + 0.5)*(math.pi/3)/24 for k in range(24)]
L = ["R^8=c_H h^2/10 + vitesse de suivi : K median (24 phases) pour h_i = 20 30 60 100 200 300"]
for cH, A in [(1.0, 0.3), (10.0, 0.3)]:
    Ks = []
    for hi in [20, 30, 60, 100, 200, 300]:
        Kl = []
        for th in v_ths:
            t0, y0 = v_init2(cH, A, th, hi)
            sol = solve_ivp(v_rhs_factory(cH, A), (t0, 300), y0, method="LSODA", rtol=1e-10, atol=1e-13, t_eval=[300])
            N, Q, rho, Nv = v_obs(300, sol.y[:, -1], cH, A)
            Kl.append(2**1.5*Nv/v_Cg())
        Ks.append(np.median(Kl))
    L.append(f"c_H={cH:4.0f} A={A}: " + " ".join(f"{k:.4f}" for k in Ks) + f"  rapport max/min {max(Ks)/min(Ks):.3f}")
open(v_out, "w").write("\n".join(L) + "\n"); print("\n".join(L))
