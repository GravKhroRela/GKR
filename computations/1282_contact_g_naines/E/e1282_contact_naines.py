"""1282 — Contact g (mélange bosons-fermions) et forme de la déviation des naines.

Entrée : la sélection des 85 naines (Local Volume Database) utilisée depuis les dossiers des rotors,
colonnes R = vlos_sigma/sl, Vl (V_loi), rhalf_physical, distance_host, vlos_sigma_em/ep.
Usage : python e1282_contact_naines.py chemin/vers/selection.csv

Modèle : log10 R = 1/2 log10(1 + (V*/V_loi)^n) ; la brisure de paires par le contact prédit n = 2.
"""
import sys, numpy as np, pandas as pd
from scipy.optimize import minimize

d = pd.read_csv(sys.argv[1])
d = d[np.isfinite(d.R) & np.isfinite(d.Vl)].copy()
d['err'] = 0.5 * (d.vlos_sigma_em + d.vlos_sigma_ep) / d.vlos_sigma

bins = [2, 4, 6, 8, 11, 15, 25, 60]
print(d.groupby(pd.cut(d.Vl, bins), observed=True).R.agg(['size', 'median']).round(2).to_string())

def ajuste(sub):
    V = sub.Vl.values; lR = np.log10(sub.R.values); e = np.where(np.isfinite(sub.err), sub.err / np.log(10), 0.1)
    def nll(p, n=None):
        lV, nn, s = (p[0], p[1], p[2]) if n is None else (p[0], n, p[1])
        w = np.sqrt(e**2 + s**2); m = 0.5 * np.log10(1 + (10**lV / V)**nn)
        return 0.5 * np.sum(((lR - m) / w)**2) + np.sum(np.log(w))
    fr = minimize(nll, [1.0, 2.0, 0.1], method='Nelder-Mead', options=dict(maxiter=8000, xatol=1e-7, fatol=1e-9))
    f2 = minimize(lambda p: nll(p, 2.0), [1.0, 0.1], method='Nelder-Mead', options=dict(maxiter=8000))
    return fr, f2

for lab, sub in [("toutes", d), ("erreur sigma < 20 %", d[d.err < 0.2]), ("sigma_obs > 5 km/s", d[d.vlos_sigma > 5])]:
    fr, f2 = ajuste(sub)
    print(f"{lab:22s} n={len(sub):3d}: n={fr.x[1]:.2f}, V*={10**fr.x[0]:.1f} km/s, disp={abs(fr.x[2]):.3f} dex ; "
          f"n=2 : V*={10**f2.x[0]:.1f}, 2dlnL={2 * (f2.fun - fr.fun):.2f}")

# résidu de taille à V_loi fixée (régression logistique sur R >= 1,3)
y = (d.R >= 1.3).astype(int).values; x = np.log10(d.Vl.values); r = np.log10(d.rhalf_physical.values)
def nll_log(c, X): z = X @ c; return np.sum(np.logaddexp(0, z) - y * z)
X1 = np.column_stack([np.ones_like(x), x]); X2 = np.column_stack([np.ones_like(x), x, r])
L1 = minimize(nll_log, np.zeros(2), args=(X1,)).fun; L2 = minimize(nll_log, np.zeros(3), args=(X2,)).fun
print(f"gain de log r_half à V_loi fixée : 2dlnL = {2 * (L1 - L2):.2f}")

# longueur de diffusion entre espèces
m, mf = 3.0, 1.4; mr = m * mf / (m + mf)
for gr in (7.3, 17.5):
    print(f"g/g_c={gr}: a_BF = {2 * 0.051 * (mr / m) * gr:.2f} à {2 * 0.087 * (mr / m) * gr:.2f} nm")
