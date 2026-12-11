"""Q3: map deposited mass to a charge slope.
(i) linear 1137 calibration; (ii) core stalling: M_charge,NFW(<r_c) = M_dep, coreNFW (Read+16, n=1)
profile with that r_c, then gNFW fit (r_s fixed) on 3-100 kpc -> beta."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import brentq, least_squares
from model import Host
h = Host()
r = np.logspace(np.log10(3), 2, 60)

def rho_core(rc):
    # M(<r) = M_NFW(<r) tanh(r/rc); rho = dM/dr / (4 pi r^2)
    f = np.tanh(r / rc)
    dM = 4 * np.pi * r ** 2 * h.rhoch(r) * f + h.Mch(r) * (1 - f ** 2) / rc
    return dM / (4 * np.pi * r ** 2)

def beta_fit(rho):
    x = r / h.rs
    res = lambda p: np.log(rho) - (p[0] - p[1] * np.log(x) + (p[1] - 3) * np.log1p(x))
    return least_squares(res, [np.log(rho[0]), 1.0]).x[1]

def rc_of_M(M):
    return brentq(lambda q: h.Mch(q) - M, 1e-3, 1e3)

print('beta pure NFW charge (3-100):', round(beta_fit(h.rhoch(r)), 3))
for rc in [1, 2, 3.5, 5, 7, 10, 15, 20, 30]:
    print(f'rc={rc:5.1f}  M_NFWch(<rc)={h.Mch(rc):.2e}  beta={beta_fit(rho_core(rc)):.3f}')
target = brentq(lambda rc: beta_fit(rho_core(rc)) - 0.50, 1, 100)
print(f'rc for beta=0.50: {target:.1f} kpc, needs M_dep = {h.Mch(target):.2e}')
for b in (0.67, 0.865):
    t = brentq(lambda rc: beta_fit(rho_core(rc)) - b, 0.1, 100)
    print(f'rc for beta={b}: {t:.1f} kpc, M = {h.Mch(t):.2e}')
NORM = 1.05e12
# deposited masses from runs
import glob
for fn in sorted(glob.glob('res_*.npz')):
    d = np.load(fn)
    Fs = d['Fs']; f1 = None
    for i, F in enumerate(Fs):
        for key in ('fA', 'fB'):
            f = d[key][i].mean()
            if F == 1.0 and key == 'fA': f1A = f
            M = f * NFORM if False else f * NORM
            lin = 0.97 - 0.10 * f / 0.225
            lin_lo, lin_hi = 0.97 - 0.10 * f / 0.15, 0.97 - 0.10 * f / 0.30
            rc = rc_of_M(M) if M > 0 else 0
            bc = beta_fit(rho_core(rc)) if rc > 0.05 else beta_fit(h.rhoch(r))
            print(f'{fn:16s} F={F:4.1f} {key} f={f:.3f} Mdep={M:.2e}  beta_lin={lin:.3f} [{lin_lo:.3f},{lin_hi:.3f}]  rc={rc:5.1f}  beta_core={bc:.3f}')
