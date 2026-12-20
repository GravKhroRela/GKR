"""V1263 Q4/Q5: (a) window [ellipticity, stability] for a_s, saturating forms, k = 0.5..5 (lapse response s=1);
(b) Solar-system anisotropy for the convex form F=(|a|/a_s)^2 ; (c) tilt of a-hat in the Milky-Way wall by M31
(point masses; M31 mass and distance de memoire: 1.3e12 Msun, 770 kpc)."""
import sys; sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings('ignore')
import numpy as np
import lib1263 as L6
from lib1263 import *
from scipy.optimize import brentq
def hess_min(fun, wv, h=1e-5):
    H = np.zeros((2, 2))
    for i in range(2):
        for j in range(2):
            ei = np.eye(2)[i]*h; ej = np.eye(2)[j]*h
            H[i, j] = (fun(wv+ei+ej) - fun(wv+ei-ej) - fun(wv-ei+ej) + fun(wv-ei-ej))/(4*h*h)
    return np.linalg.eigvalsh(H)[0]
fms = {'s2/(1+s2)': lambda wv: wv[1]**2/(wv@wv + 1.0),
       '1-exp(-s2)': lambda wv: (1-np.exp(-(wv@wv)))*wv[1]**2/max(wv@wv, 1e-300)}
Gmax2 = (up[idx]**2).max()
for form, f in fms.items():
    c0 = max(-hess_min(f, R*np.array([np.cos(t), np.sin(t)])) for R in np.linspace(0.05, 5, 100) for t in np.linspace(0, np.pi/2, 61))
    print(f'F={form}: c0 = {c0:.3f}')
    for kp in (0.5, 1.0, 2.0, 3.0, 5.0):
        s_ell = np.sqrt(kp*Gmax2*c0/(2*Bc))
        try: s_st = brentq(lambda ws: mineig(block(kp, form, ws, s=1.0)), 1e-8, 1.0)
        except ValueError: s_st = np.nan
        print(f'   k={kp:3.1f}: elliptic a_s > {s_ell:.2e} ; stable a_s < {s_st:.2e} a0 -> window {"yes" if s_st > s_ell else "no"}'
              + (f' (ratio {s_st/s_ell:.2f})' if s_st > s_ell else ''))
# (b) convex form at the Sun (R0 = 8.2 kpc), anisotropy of the effective Newton stiffness k u'^2/(B a_s^2)
r = x*U.Lkpc; i8 = np.argmin(abs(r-8.2))
for kp, ws in ((0.5, 7.8e-3), (1.0, 1.1e-2), (2.0, 1.56e-2)):
    print(f'(b) convex F=(a/a_s)^2, k={kp}, a_s={ws:.2e} a0 (stability limit): anisotropy of G at the Sun ~ k u\'^2/(B a_s^2) = '
          f'{kp*up[idx][i8]**2/(Bc*ws**2):.2e}  (u\'={up[idx][i8]:.3e}/L)')
print(f'    saturating forms at the Sun: k u\'^2/(B w^2) with w = g_sun(1 AU)/a0 = {5.93e-3/1.132e-10:.2e}: '
      f'{up[idx][i8]**2/(Bc*(5.93e-3/1.132e-10)**2):.1e}')
# (c) M31
G_ = 6.6743e-11; MS = 1.98847e30; KPC = 3.0856775814913673e19
Mmw = U.msun(Pr.Mtot) + 6e10; M31 = 1.3e12; d = 770.0
print(f'(c) MW total mass (profile D) = {Mmw:.3e} Msun ; M31 = {M31:.1e} Msun at {d} kpc (de memoire)')
for rk in (391, 450, 550, 700):
    for ang in (0, 90, 180):
        a = np.radians(ang); p = rk*np.array([np.cos(a), np.sin(a)])
        gmw = -G_*Mmw*MS*p/np.linalg.norm(p)**3/KPC**2
        q = p - np.array([d, 0.0]); g31 = -G_*M31*MS*q/np.linalg.norm(q)**3/KPC**2
        gt = gmw + g31
        tilt = np.degrees(np.arccos(abs(gt@p)/(np.linalg.norm(gt)*np.linalg.norm(p))))
        print(f'   r={rk} kpc, angle to M31 {ang:3d} deg: |g_M31|/|g_MW| = {np.linalg.norm(g31)/np.linalg.norm(gmw):.2f}, '
              f'tilt of a-hat from MW radial = {tilt:5.1f} deg, |a|/a0 = {np.linalg.norm(gt)/1.132e-10:.2e}')
