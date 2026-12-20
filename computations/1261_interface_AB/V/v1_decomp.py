"""V1261 - Q2 : decomposition du terme de champ de la courbure R (note eq. courbure, §17)
F(lam,w) = lam v(w) - (1-lam)^2 w^2/2 = F_lin + F_exc
  F_lin = (1-lam) f_inact(w) + lam f_act(w),  f_inact = -w^2/2,  f_act = v(w)   (difference de phases en volume)
  F_exc = lam(1-lam) w^2/2                                                    (exces de paroi, nul dans les deux phases)
Terme de champ de R : (1/N) int x^2 (2 B w lam'/x) d_lam d_w F xi^2 dx, avec d_lam d_w F_lin = v'(w)+w,
d_lam d_w F_exc = (1-2 lam) w.  Lecture A-B : d_w(f_act - f_inact) = v' + w > 0 (le champ defavorise la phase active)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from lib1255 import *
import lib_dipole as LD

d = np.load('/home/claude/gkr/dossier_1255/V/prof_D.npz'); m = Model('D', x=d['x']); U = m.U
Pr = LD.Profile(m, d['u'], d['M'], float(d['Mtot']))
A = Pr.R_analytic()
print(f"R = {A['R']:+.5f} (grad {A['grad']:+.5f}, champ {A['field']:+.5f}, cohesion {A['Dk']:+.1e}), N = {A['N']:.6f}")
x = np.linspace(1e-4, 6.0, 400001)
u1 = Pr.us(x, 1); lam, lu, _ = lam_of_u(Pr.us(x)); lp = lu * u1
w = np.minimum(Pr.wfield(x), 0.99); X = LD.xi_note(x)
B = U.B; N = A['N']
base = x**2 * (2 * B * w * lp / x) * X**2
parts = {'v_prime (actif)': vp(w), 'w (inactif, -w^2/2)': w, 'exces (1-2lam)w': (1 - 2 * lam) * w}
tot = 0
for k, f in parts.items():
    val = np.trapezoid(base * f, x) / N; tot += val
    print(f"  champ, part {k:22s}: {val:+.5f}")
print(f"  somme = {tot:+.5f}  (doit valoir {A['field']:+.5f})")
# bulk / exces
bulk = np.trapezoid(base * (vp(w) + w), x) / N; exc = np.trapezoid(base * (1 - 2 * lam) * w, x) / N
print(f"  => difference de phases en volume (F_lin) : {bulk:+.5f} ; exces de paroi lam(1-lam)w^2/2 : {exc:+.5f}")
# valeurs dans la paroi
r = x * U.Lkpc
for rk in (181, 300, 391, 550, 700):
    i = np.argmin(abs(r - rk))
    print(f"  r={rk} kpc: lam={lam[i]:.3f} w={w[i]:.4e} v'(w)={vp(w[i]):.2e} w={w[i]:.2e} -> rapport v'/w = {vp(w[i])/w[i]:.3f}")
# test du signe 'sharp wall' : dE = (eps^2/6) 4 pi R^2 d_r Delta f(R) avec Delta f = B (v + w^2/2) (reduit, E_u = 4 pi Pi0 L^3)
x50 = 549.9 / U.Lkpc; w50 = Pr.wfield(np.array([x50]))[0]
dDf = B * (vp(w50) + w50) * (-2 * w50 / x50)
print(f"paroi mince a R50: d_r Delta f = {dDf:+.4e} (Pi0/L) < 0 -> dE = (eps^2/6) R^2 d_rDf (unites E_u) = {x50**2*dDf/6:+.4e} eps^2")
# A-B : f_A - f_B = Df0 - (chi_A - chi_B) H^2/2 ; d_H(f_A-f_B) < 0 et A au maximum du champ -> d_r(f_A - f_B) > 0 : rappel.
