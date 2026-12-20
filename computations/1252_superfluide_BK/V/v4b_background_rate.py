"""1252 / V - Q3: thermalisation rate of the cold background by a lambda-independent quartic at the Ly-alpha bound.
Gamma (Bose-enhanced) at rhobar for sigma_bg = 0.1 / 1 / 10 km/s, in units of H0. Run: python3 -I -B v4b_background_rate.py"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1252/V')
import numpy as np
from lib1252 import m_kg, HPL, RHO_SI, RHOBAR_C, GYR_S
H0 = 67.4 / 977.8 / GYR_S   # 1/s
out = []
for m in (6e-3, 1.2e-2):
    mk = m_kg(m)
    for a in (1.4e-26, 1e-25):
        row = []
        for v in (0.1, 1.0, 10.0):
            rho = RHOBAR_C * RHO_SI; vv = v * 1e3
            nocc = (rho / mk) * (HPL / (mk * vv))**3
            G_ = nocc * vv * rho * 8 * np.pi * a**2 / mk
            row.append('%.1e' % (G_ / H0))
        out.append('m = %.0e eV, a = %.1e m: Gamma/H0 at rhobar for sigma_bg = 0.1/1/10 km/s: %s' % (m, a, ' / '.join(row)))
print('\n'.join(out)); open('/home/claude/gkr/dossier_1252/V/v4b_background_rate_out.txt', 'w').write('\n'.join(out) + '\n')
