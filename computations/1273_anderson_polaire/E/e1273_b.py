# E 1273 (suite) — bornes par le vrai critère : q à 1 % de la loi à g_b = 4e-5 a0 (comme 1272 Q4)
# Noyaux à y fini : P1 K = int N E/(E^2+G^2)/... ; P2 K = int N/E Theta(E-h) ; P3 K = int N/E <Theta(E-|delta|)> ; temp. : int N tanh(E/th)/E
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
XM = 1/3
def Kq(f, y, pts=()):
    v, _ = quad(lambda x: 3*x*f(np.sqrt(x*x+y*y)), 0, XM, points=list(pts), limit=500, epsabs=1e-16, epsrel=1e-12)
    return v
def K_law(y): return np.sqrt(1+9*y*y) - 3*y
def K_P1(y, G): return Kq(lambda E: 1/E * E*E/(E*E+G*G), y, [G])
def K_P2(y, h):
    if y >= h: return K_law(y)
    xh = np.sqrt(h*h-y*y)
    v, _ = quad(lambda x: 3*x/np.sqrt(x*x+y*y), xh, XM, epsabs=1e-16, epsrel=1e-12); return v
def K_T(y, th): return Kq(lambda E: np.tanh(E/th)/E, y, [min(th, 0.3)])
def K_P3(y, w, a=np.pi/2, n_ct=4000, n_ph=2000):
    # couches : xi = ct/3 ; poids N dxi/E avec xi = ct/3 -> 3 xi dxi = ct dct /3 ; flip si E < |delta|
    ct = (np.arange(n_ct)+0.5)/n_ct; ph = (np.arange(n_ph)+0.5)/n_ph*2*np.pi
    CT, PH = np.meshgrid(ct, ph, indexing="ij"); ST = np.sqrt(1-CT**2)
    E = np.sqrt((CT/3)**2 + y*y)
    d = np.abs(w*(np.cos(a)*CT + np.sin(a)*ST*np.cos(PH)))
    occ = (E > d).mean(axis=1)
    # int_0^{1/3} 3 xi /E dxi = int_0^1 (ct/3)/E dct  (car 3 xi dxi = 3 (ct/3)(dct/3))
    return np.trapezoid(np.concatenate([[0.0], (ct/3)/np.sqrt((ct/3)**2+y*y)*occ]), np.concatenate([[0.0], ct]))
def q_of_gb(gb, Kf):
    y = brentq(lambda y: 12*y*(1-Kf(y)) - gb, 1e-9, 0.4, xtol=1e-15, rtol=1e-12)
    return 6*y*Kf(y), y
gb0 = 4e-5
ql, y0 = q_of_gb(gb0, K_law)
out = [f"loi : g_b = 4e-5 a0 -> y = {y0:.6e}, q/a0 = {ql:.6e}"]
# contrôle précision de K_P3 (w=0) contre la loi
out.append(f"contrôle K_P3(w=0) vs loi à y0 : {K_P3(y0, 0.0):.8f} vs {K_law(y0):.8f}")
def bound(Kfam, lo, hi):
    f = lambda s: q_of_gb(gb0, lambda y: Kfam(y, s))[0]/ql - 0.99
    return brentq(f, lo, hi, xtol=1e-12)
bT = bound(K_T, 1e-6, 5e-3)
b1 = bound(K_P1, 1e-8, 1e-3)
b2 = bound(K_P2, 1e-6, 5e-3)
out.append(f"99 % du supplément à 4e-5 a0 : theta_max = {bT:.3e} (1272 : 6,21e-4) ; Gamma_max = {b1:.3e} ; h_max = {b2:.3e} (y0 = {y0:.3e})")
# P3 : balayage grossier puis bissection
ws = np.array([1e-4, 3e-4, 6e-4, 9e-4, 1.2e-3, 1.5e-3])
rs = [q_of_gb(gb0, lambda y: K_P3(y, w))[0]/ql for w in ws]
out.append("P3 (a = pi/2) q/q_loi : " + " ".join(f"[w={w:.1e}: {r:.4f}]" for w, r in zip(ws, rs)))
i = next(k for k, r in enumerate(rs) if r < 0.99) if any(r < 0.99 for r in rs) else None
if i:
    b3 = brentq(lambda w: q_of_gb(gb0, lambda y: K_P3(y, w))[0]/ql - 0.99, ws[i-1], ws[i], xtol=1e-7)
    out.append(f"   w_max (a = pi/2) ≈ {b3:.3e}")
out.append("Comparaison avec la borne par eps_G constant (|eps_G| <= 1,3e-4) : theta 3,1e-5 ; Gamma 1,4e-5 ; h 2,2e-5 ; w 3,4e-5")
txt = "\n".join(out); print(txt)
open("/home/claude/dossiers/1273_anderson_polaire/E/e1273_b_out.txt", "w").write(txt + "\n")
