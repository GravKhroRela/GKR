"""P3 check: the full thermal law (linear spectrum).
d(y,theta) = int N (y/E) tanh(E/theta), g_b = 2B(y-d), q = B d  (a0 = 1, B = 6).
(i) at q << theta: g_b/q -> eps_th = 2[1-D'(0,theta)] (susceptibility, gamma = 1);
(ii) the thermal deformation is NOT a clean eps_G: the Newtonian regime appears at q ~ theta,
     the same scale as the crossover eps_th*a0 ~ 4.2 theta, so the scaling form differs.
Compare the fraction of the deep supplement kept, q/sqrt(a0 g_b), with the eps_G deformation."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
B = 6.0
def d_of(y, th):
    return quad(lambda x: 3*x*y/np.hypot(x, y)*np.tanh(np.hypot(x, y)/th), 0, 1/3,
                points=[th, 10*th, y], limit=400)[0]
for th in [1e-4, 1e-3]:
    epsth = 6*th*np.log(2)
    print(f"theta={th:.0e}: eps_th = 6 theta ln2 = {epsth:.4e}")
    for y in [1e-3*th, 1e-2*th, 0.1*th, th, 10*th]:
        d = d_of(y, th); q = B*d; gb = 2*B*(y-d)
        # eps_G model with same g_b: eps q + q^2 = g_b (lowest order)
        qe = 0.5*(-epsth + np.sqrt(epsth**2 + 4*gb))
        print(f"   y/theta={y/th:7.3g}: q={q:.3e} g_b/q={gb/q:.4e}  kept q/sqrt(g_b)={q/np.sqrt(gb):.4f}"
              f"  eps_G-model kept={qe/np.sqrt(gb):.4f}")
# threshold: g_b at which q(theta)/q(theta=0) = 0.99 (same g_b), and the theta for the article's criterion
def q_at(gb, th):
    if th == 0:
        f = lambda y: 2*B*(y - y*(np.sqrt(1+9*y*y)-3*y)) - gb
    else:
        f = lambda y: 2*B*(y - d_of(y, th)) - gb
    y = brentq(f, 1e-14, 10)
    return B*(y - gb/(2*B))
print("ratio q(theta)/q(0) at fixed g_b, and g_b where it is 0.99:")
for th in [1e-5, 1e-4, 1e-3]:
    epsth = 6*th*np.log(2)
    r = lambda lg: q_at(np.exp(lg), th)/q_at(np.exp(lg), 0) - 0.99
    lg = brentq(r, np.log(1e-4*epsth**2), np.log(1e4*epsth**2))
    gb_eps = (epsth/(2*0.01005))**2
    print(f"  theta={th:.0e}: thermal g_b(99%)={np.exp(lg):.3e} a0 ; eps_G model with eps_th: {gb_eps:.3e} a0 ;"
          f" ratio {np.exp(lg)/gb_eps:.3f}")
# theta such that 99% kept down to g_b = 4e-5 a0 (article's criterion behind eps <= 1.3e-4)
f = lambda lth: q_at(4e-5, np.exp(lth))/q_at(4e-5, 0) - 0.99
th99 = np.exp(brentq(f, np.log(1e-7), np.log(1e-3)))
print(f"theta_lin for 99% of the deep supplement at g_b = 4e-5 a0: {th99:.3e}  (eps-mapping gives 3.13e-05)")

# four-state realisation: d = int N (y/E) tanh(xi E/theta)
def d4(y, th):
    return quad(lambda x: 3*x*y/np.hypot(x, y)*np.tanh(x*np.hypot(x, y)/th), 0, 1/3,
                points=sorted({min(np.sqrt(th),0.3), min(10*np.sqrt(th),0.33)}), limit=400)[0]
def q4_at(gb, th):
    y = brentq(lambda y: 2*B*(y - d4(y, th)) - gb, 1e-14, 10)
    return B*(y - gb/(2*B))
print("four states: susceptibility check and thresholds")
C = quad(lambda u: 1-np.tanh(u*u), 0, np.inf)[0]
th = 1e-6; y = 1e-7
print(f"  theta=1e-6, y=1e-7: g_b/q={2*B*(y-d4(y,th))/(B*d4(y,th)):.4e}  eps_th=6C sqrt(theta)={6*C*np.sqrt(th):.4e}")
for crit in [4e-5, 1e-3]:
    f = lambda lth: q4_at(crit, np.exp(lth))/q_at(crit, 0) - 0.99
    t4 = np.exp(brentq(f, np.log(1e-14), np.log(1e-3)))
    f = lambda lth: q_at(crit, np.exp(lth))/q_at(crit, 0) - 0.99
    tl = np.exp(brentq(f, np.log(1e-8), np.log(1e-2)))
    print(f"  99% of the deep supplement kept at g_b={crit:.0e} a0: theta_lin <= {tl:.2e}, theta_4states <= {t4:.2e}")
# tail of the four-state deficit at y >> theta: 1 - q(T)/q(0)
for gb in [1e-4, 1e-3, 1e-2]:
    print(f"  theta=1e-8, g_b={gb:.0e}: 1 - q4/q0 = {1-q4_at(gb,1e-8)/q_at(gb,0):.3e}")
