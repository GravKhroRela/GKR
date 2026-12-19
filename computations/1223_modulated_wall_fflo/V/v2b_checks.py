"""1223 / V - checks of v2: grid convergence and the k -> infinity limit
E_P(inf)/zeta^2 = -(1/4piG)(1/4) int q^2 lam0'^2 lam0/(2 - lam0) dx (local cancellation of the curl)."""
import numpy as np
from lib1223 import *
import v2_wall_corrugation_Pv as v2
out = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
N = n_mw()
for r0, w in [(180.0, 100.0), (250.0, 600.0)]:
    a = v2.E_P(3 / w, r0, w, n=6000)[0]; b = v2.E_P(3 / w, r0, w, n=24000)[0]
    p(f"r0={r0:.0f} w={w:.0f}: E_P(3/w) n=6000 {a/PI0:+.6e}, n=24000 {b/PI0:+.6e} (rel {abs(a-b)/abs(b):.1e})")
    x = np.linspace(r0, r0 + w, 200001)
    lam, lamp, u, up = v2.profile(x, r0, w)
    q = np.where(x >= REX, G * N / x**2, G * N / REX**2)
    Einf = -np.trapezoid(q**2 * lamp**2 * lam / (2 - lam), x) / (4 * FOURPIG)
    big = v2.E_P(3000 / w, r0, w, n=60000)[0]
    p(f"   k -> inf analytic {Einf/PI0:+.6e} ; numeric k = 3000/w {big/PI0:+.6e}")
open(__file__.replace(".py", "_out.txt"), "w").write("\n".join(out) + "\n")
