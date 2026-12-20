# E 1273 (suite 2) — P3 Doppler (a = pi/2) avec fraction angulaire exacte : occ = 1 - (2/pi) arccos(E/(w st)) si E < w st
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
XM = 1/3
def K_law(y): return np.sqrt(1+9*y*y) - 3*y
def K_P3(y, w):
    def f(ct):
        xi = ct/3; E = np.sqrt(xi*xi+y*y); st = np.sqrt(max(1-ct*ct, 0.0)); A = w*st
        occ = 1.0 if E >= A else 1 - (2/np.pi)*np.arccos(E/A)
        return xi/E*occ
    # int_0^{1/3} 3 xi /E dxi = int_0^1 (ct/3)/E dct
    pts = []
    if w > y: pts = [min(3*np.sqrt(max(w*w-y*y,0))*0.999, 0.999)]
    v, _ = quad(f, 0, 1, points=pts, limit=500, epsabs=1e-15, epsrel=1e-12)
    return v
def q_of_gb(gb, Kf):
    y = brentq(lambda y: 12*y*(1-Kf(y)) - gb, 1e-9, 0.4, xtol=1e-15, rtol=1e-12); return 6*y*Kf(y), y
gb0 = 4e-5; ql, y0 = q_of_gb(gb0, K_law)
out = [f"contrôle K_P3(w=0)={K_P3(y0,0.0):.12f} loi={K_law(y0):.12f}"]
for w in [3e-4, 1e-3, 1.06e-3, 1.2e-3, 1.5e-3]:
    out.append(f"  w={w:.2e}: q/q_loi={q_of_gb(gb0, lambda y: K_P3(y,w))[0]/ql:.6f}")
wm = brentq(lambda w: q_of_gb(gb0, lambda y: K_P3(y,w))[0]/ql - 0.99, 1e-4, 3e-3, xtol=1e-9)
out.append(f"w_max (a = pi/2, 99 %) = {wm:.4e} ; y0 = {y0:.4e}")
# eps_G petit y : contrôle du coefficient 12/pi
for w in [1e-4, 1e-3]:
    out.append(f"  eps_G(y->0) w={w}: {2*(1-K_P3(1e-12,w)):.6e} vs (12/pi) w = {12/np.pi*w:.6e}")
txt = "\n".join(out); print(txt); open("/home/claude/dossiers/1273_anderson_polaire/E/e1273_c_out.txt","w").write(txt+"\n")
