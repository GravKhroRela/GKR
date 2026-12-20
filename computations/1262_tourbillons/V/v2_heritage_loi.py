"""Dossier 1262 - V. Effet sur la loi d'une rotation heritee portee rigidement par la charge compacte du cas D.
Estimation de champ faible / regime profond (ordre de grandeur, [Ca]) :
equilibre de la charge  g_b - V'(q) + <centrifuge> = 0, V'(q) ~ q^2/a0 en regime profond
=> V'(q) = g_b - (2/3) Omega^2 r ; q relu sur la loi (signe : la rotation affaiblit le soutien requis)  (moyenne spherique de varpi^2 -> 2 r^2/3, comme la note sec. 60).
Etalonnage : avec Omega de la note on doit retrouver l'ordre de max|delta_g| = 0,125 % (sec. 60).
"""
import sys
import numpy as np
sys.path.insert(0, '/home/claude/gkr/dossier_1255/V')
import lib1255 as L

G, KPC = L.G, L.KPC
MB, rb = L.MB, L.RB_KPC * KPC
A0 = L.A0
Om_note = 4.7281e-19
Om_inh = {'R_200': 8.138e-18, 'R_c': 7.040e-18, 'R_i': 1.199e-17}
r = np.linspace(5, 180, 351) * KPC
gb = G * MB * r / (r**2 + rb**2)**1.5
# loi profonde/complete simple : q tel que q^2/(q+a0)... on prend la loi nu simple q = g_b*(nu-1), nu = 1/2 + sqrt(1/4 + a0/g)
def qlaw(g):
    nu = 0.5 + np.sqrt(0.25 + A0 / g)
    return g * (nu - 1)
q0 = qlaw(gb)
def dg(Om):
    cen = (2 / 3) * Om**2 * r
    geff = gb - cen  # la charge ne sent que g_b - V'(q) (v27 l.834) : la rotation demande une force nette centripete
    q1 = np.where(geff > 0, qlaw(np.maximum(geff, 1e-40)), 0.0)
    # ecart rapporte a g_b + q (comme la note)
    return np.abs(q1 - q0) / (gb + q0), cen / gb
d, c = dg(Om_note)
print(f'etalonnage Omega note : max delta_g = {d.max()*100:.3f} % (note sec. 60 : 0,125 %) ; centrifuge/g_b(180) = {c[-1]*1.5*100:.3f} % (x3/2 -> equateur)')
for k, Om in Om_inh.items():
    d, c = dg(Om)
    out = []
    for rk in (50, 100, 150, 180):
        i = np.argmin(abs(r / KPC - rk))
        out.append(f'{rk} kpc: {d[i]*100:.1f} %')
    print(f'Omega_inh ({k}) = {Om:.3e} : delta_g ' + ' ; '.join(out))
# spin parameter tolere pour max delta_g <= 1 % et 4,5 % (ecart a la loi deja present)
for tol in (0.01, 0.045):
    lo, hi = 1e-20, 1e-16
    for _ in range(80):
        mid = np.sqrt(lo * hi)
        if dg(mid)[0].max() > tol:
            hi = mid
        else:
            lo = mid
    print(f'max delta_g <= {tol*100:.1f} % : Omega <= {lo:.3e} = {lo/Om_note:.2f} Omega_note ;'
          f' lambda\' tolere ~ {0.035*lo/Om_inh["R_200"]:.4f} (R_200)')

from math import erf, log, sqrt
for lt in (0.0053, 0.0113):
    print(f"fraction log-normale (0,035 ; 0,5) sous lambda'={lt}: {0.5*(1+erf(log(lt/0.035)/(0.5*sqrt(2)))):.2e}")
for k, Om in Om_inh.items():
    c = (2/3)*Om**2*r/gb
    i = np.where(c >= 1)[0]
    print(f"{k}: centrifuge moyen >= g_b des {r[i[0]]/KPC:.0f} kpc" if len(i) else f"{k}: centrifuge moyen < g_b jusqu'a 180 kpc (max {c.max():.2f})")
    ceq = Om**2*r/gb
    j = np.where(ceq >= 1)[0]
    print(f"   equateur : Omega^2 r >= g_b des {r[j[0]]/KPC:.0f} kpc" if len(j) else f"   equateur : max {ceq.max():.2f}")
