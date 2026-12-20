"""1264 - V. v1 : refaire l'alerte de 1262 de facon independante (rotation rigide, moyenne spherique).
Loi de la v27 complete (V'(q) = 2q[(1-q/a0)^(-1/2)-1]) au lieu de la loi nu simple de 1262.
"""
import numpy as np
from math import erf, log, sqrt
from lib1264 import *

Iz = Iz_profile()
print(f'M_c = {MC:.4e} kg ({MC/MSUN:.4e} Msun), bord {R_EDGE/KPC:.2f} kpc, I_z = {Iz:.4e} kg m^2 (note 1,648e85)')
Om_note = 4.7281e-19
Jstar = Om_note * Iz
print(f'J* = Omega_note I_z = {Jstar:.4e} J s')

r = np.linspace(5, 180, 701) * KPC
g = gb(r)
q0 = qlaw(g)

for lab, dc in (('R_200c', 200.0), ('R_vir (Delta=340 rho_m)', 340 * OM_M)):
    Mt, R, V = virial(dc)
    j = jbar(0.035, dc)
    J = j * MC
    print(f'\n{lab}: M_t = {Mt/MSUN:.3e} Msun, R = {R/KPC:.1f} kpc, V = {V/1e3:.1f} km/s ; '
          f'j = {j:.3e} m2/s ; J_inh(0,035)/J* = {J/Jstar:.2f}')
    Om = J / Iz
    c0 = (2 / 3) * Om**2 * r
    q1 = qlaw(g - c0)
    dg = (q1 - q0) / (g + q0)
    for rk in (50, 100, 150, 180):
        i = np.argmin(abs(r / KPC - rk))
        print(f'   {rk} kpc : Omega^2 r/g_b = {Om**2*r[i]/g[i]:.3f} ; delta_g(l=0) = {dg[i]*100:+.2f} % ; '
              f'lineaire -c0/(q V\'\') / (1+g_b/q) = {-c0[i]/(q0[i]*vpp(q0[i]))*q0[i]/(g[i]+q0[i])*100:+.2f} %')
    ieq = np.where(Om**2 * r >= g)[0]
    print(f'   equateur non lie des {r[ieq[0]]/KPC:.0f} kpc' if len(ieq) else '   equateur lie')
    print(f'   v_eq(172,5 kpc) = {Om*172.5*KPC/1e3:.1f} km/s')

# comparateur : q V''(q) / g_b
print('\nComparateur q V\'\'(q) / g_b et (rapport v27) g/g_b :')
for rk in (10, 50, 100, 150, 180):
    i = np.argmin(abs(r / KPC - rk))
    print(f'   {rk} kpc : q V\'\'/g_b = {q0[i]*vpp(q0[i])/g[i]:.3f} ; (g_b+q)/g_b = {(g[i]+q0[i])/g[i]:.2f} ; '
          f'F = (2/3)/V\'\'(q) [delta_g/g = -F (v_eq/V)^2, l=0] = {(2/3)/vpp(q0[i]):.2f}')

# tolerances (R_200c)
Mt, R, V = virial(200.0)
def maxdg(lam, rmax=180):
    Om = jbar(lam) * MC / Iz
    q1 = qlaw(g - (2 / 3) * Om**2 * r)
    m = r <= rmax * KPC
    return np.max(np.abs((q1 - q0) / (g + q0))[m])
for tol in (0.01, 0.045, 0.14):
    lo, hi = 1e-4, 0.2
    for _ in range(60):
        mid = sqrt(lo * hi)
        if maxdg(mid) > tol:
            hi = mid
        else:
            lo = mid
    frac = 0.5 * (1 + erf(log(lo / 0.035) / (0.5 * sqrt(2))))
    print(f'max|delta_g| (5-180 kpc) <= {tol*100:.1f} % : lambda\' <= {lo:.4f} ; fraction log-normale (0,035 ; 0,5) sous ce seuil : {frac:.3f}')
