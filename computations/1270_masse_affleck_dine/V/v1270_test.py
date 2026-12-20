# v1270_test.py -- tests internes : (i) formulation alternative en u (repere physique) avec x = ln tau,
# (ii) A = 0 -> charge conservee, (iii) c_H = A = 0, sans terme NL -> N conserve
import math, numpy as np
from scipy.integrate import solve_ivp
exec(open('/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_core.py').read())
v_out = '/home/claude/dossiers/1270_masse_affleck_dine/V/v1270_test_out.txt'
L = []
def v_rhs_u(cH, A):
    # y = (u1,u2, du1/dtau, du2/dtau), variable x = ln tau : dy/dx = tau dy/dtau
    def f(x, y):
        t = math.exp(x); h = 0.5/t
        u = complex(y[0], y[1]); up = complex(y[2], y[3])
        F = (1 - cH*h*h)*u + 10*abs(u)**8*u + 2*A*u.conjugate()**5
        upp = -3*h*up - F
        return [t*up.real, t*up.imag, t*upp.real, t*upp.imag]
    return f
for cH, A, th in [(1.0, 0.3, 0.2), (10.0, 1.0, 0.4), (3.0, 0.1, 0.9)]:
    t0, yv = v_init(cH, A, th, 100.0)
    v = complex(yv[0], yv[1]); vp = complex(yv[2], yv[3])
    u = v*t0**-0.75; up = (vp - 0.75*v/t0)*t0**-0.75
    sol = solve_ivp(v_rhs_u(cH, A), (math.log(t0), math.log(400.0)), [u.real, u.imag, up.real, up.imag],
                    method="Radau", rtol=1e-11, atol=1e-16)
    t = 400.0; y = sol.y[:, -1]
    u = complex(y[0], y[1]); up = complex(y[2], y[3])
    om = math.sqrt(1 - cH*0.25/t**2)
    N = t**1.5*(0.5*abs(up)**2 + 0.5*om**2*abs(u)**2)/om
    Q = t**1.5*(u.conjugate()*up).imag
    Ku = 2**1.5*N/v_Cg()
    r = v_run(cH, A, th, hi=100, tend=400)
    L.append(f"(i) c_H={cH} A={A} th={th}: K(u, ln tau, Radau) = {Ku:.5f} ; K(v, LSODA) = {r['K']:.5f} ; eps {abs(Q)/N:.5f} vs {r['eps']:.5f}")
r = v_run(3.0, 0.0, 0.3, hi=100, tend=400)
L.append(f"(ii) A=0 : eps final = {r['eps']:.2e} (attendu 0)")
f0 = v_rhs_factory(0.0, 0.0)
y0 = [1.0, 0.0, 0.0, 1.0]
sol = solve_ivp(lambda t, y: [y[2], y[3], -(1 + 0.75*0.25/t**2)*y[0], -(1 + 0.75*0.25/t**2)*y[1]], (1.0, 400.0), y0,
                method="LSODA", rtol=1e-11, atol=1e-14, t_eval=[50.0, 400.0])
Ns = [v_obs(tt, sol.y[:, k], 0.0, 0.0)[3] for k, tt in enumerate(sol.t)]
L.append(f"(iii) champ libre : N(50)={Ns[0]:.8f} N(400)={Ns[1]:.8f} (invariant adiabatique)")
open(v_out, "w").write("\n".join(L) + "\n"); print("\n".join(L))
