"""V1261 - Q3 premier ordre (profil D fige) : courbure R et min H_1 pour un terme c B g(lam) w^2."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1261/V")
from lib1261 import *
from scipy.optimize import brentq
d = np.load('/home/claude/gkr/dossier_1255/V/prof_D.npz'); m = Model('D', x=d['x']); U = m.U
Pr = LD.Profile(m, d['u'], d['M'], float(d['Mtot']))
R0 = Pr.R_analytic()['R']
ev0 = H1_min(Pr, 0.0, 'wall')[0]
print(f"profil D : R0 = {R0:+.5f}, min H1 = {ev0[0]:+.5f}")
for gn in ('bulk', 'wall', 'wall2'):
    s = R_extra(Pr, 1.0, gn)
    cR = -R0 / s
    fH = lambda c: H1_min(Pr, c, gn)[0][0]
    try:
        cH = brentq(fH, 0.0, 200.0)
    except Exception as e:
        cH = np.nan
    print(f"g={gn:5s}: dR/dc = {s:+.5f} -> R=0 a c = {cR:.4f} ; min H1 = 0 a c = {cH:.4f}")
    for c in (0.5, 1, 2, 5):
        print(f"      c={c}: R = {R0 + c*s:+.4f}, min H1 = {fH(c):+.4f}")
# loi : terme de volume g=-lam -> v'(w) - 2 c w = y a lam = 1
cb = -R0 / R_extra(Pr, 1.0, 'bulk')
ww = np.array([0.02, 0.046, 0.1, 0.3, 0.5, 0.8])
print("volume g=-lam, c =", round(cb, 4), ": v'(w) - 2cw =", np.round(vp(ww) - 2 * cb * ww, 4), "pour w =", ww,
      "(negatif -> pas de solution de la loi : regime profond detruit)")
# terme deja present dans F : exces lam(1-lam)w^2/2 => c_existant = 1/2
print(f"terme deja present dans F (c = 1/2, g = lam(1-lam)) : contribution {0.5*R_extra(Pr,1.0,'wall'):+.5f}")
