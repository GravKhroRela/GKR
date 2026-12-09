import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1103/V")
from prof import *
from scipy.integrate import quad
for g in [0.1, 1.0, 1.5]:
    x = 3.7
    print(g, mu(x, g), quad(lambda t: t**(2-g)*(1+t)**(g-3), 0, x)[0])
print("NFW", np.log(1+3.7)-3.7/4.7)
for d in read_table():
    p = profile(d)
    print(d["name"], f"rs={p.rs:.3f} rhos={p.rhos:.3e} M200chk={p.M(r200(d['M200']))/d['M200']:.4f} rho150chk={p.rho(0.15)/d['rho150']:.4f} r200={r200(d['M200']):.1f} c={r200(d['M200'])/p.rs:.1f} localslope150={p.slope(0.15):.2f}")
