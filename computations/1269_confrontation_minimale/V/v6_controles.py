"""1269 / V -- controles : forme fermee de r_f ; 1/(G a0) ; galaxie depassee dans la variante chaude."""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1269/V')
import numpy as np
from lib1269 import *
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
G_SI = 6.674e-11
for m, V in ((3.0, 200.0), (2.5, 200.0), (3.0, 60.0)):
    mk = m * EVKG; Vs = V * 1e3
    rf = np.sqrt(H_SI ** 3 / (4 * np.pi ** 2.5 * ZETA32 * G_SI * mk ** 4 * Vs)) / KPC
    P(f'm={m} eV V_f={V} : r_f forme fermee = {rf:.0f} kpc ; numerique = {r_front_deep(V, m):.0f} kpc ; '
      f'M_c(<r_f) = V^2 r_f/G = {V**2*rf/G:.2e} Msun')
P(f'1/(G a0) = {1/(G*A0):.1f} Msun km^-4 s^4 ; avec a0 = 1,105e-10 : {1/(G*A0*1.105/1.132):.1f}')
tab = sparc_table()
for n, t in tab.items():
    d = sparc_curve(n); vf = t['Vflat'] if t['Vflat'] > 0 else np.nanmax(d[-3:, 1])
    rfh = r_front_deep(vf, 3.0, 1.708 * vf)
    if d[-1, 0] > rfh:
        P(f'variante chaude 3 eV : {n} R_last = {d[-1,0]:.0f} kpc > r_f = {rfh:.0f} kpc (V_f = {vf:.0f}, Q = {t["Q"]})')
open('/home/claude/gkr/dossier_1269/V/v6_controles_out.txt', 'w').write('\n'.join(out) + '\n')
