"""1240 / V - Q1 complement: free-rotor (isolated) Hardy threshold of the LMC truncated at r_J and 2 r_J.
Relevant only if the LMC sat where the host activity lam_h < 1 (outer host domain); at D = 49 kpc lam_h = 1.
Run: python3 -I v1c_lmc_hardy.py"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1240/V')
from lib1240 import *
from lib1230 import MW
D = 49.01
gb = MW.gb(D); qh = q_law(gb); Vh = np.sqrt((gb + qh) * D)
lines = []
for nm, sat in (('iso V=92 rc=1', IsoSat(92.0, 1.0, 3.2e9, 1.5)),
                ('Hern 1.38e11 a=16.1', HernSat(1.38e11, hern_a_from_V(1.38e11, 91.7, 8.7), 3.2e9, 1.5))):
    rJ = jacobi(sat, D, Vh)
    for f in (1, 2):
        s = s_crit(qh, sat.qs, sat.rho, f * rJ, mode='free')
        lines.append('%-20s R = %d r_J = %.1f kpc : V_inf,sp = %.1f km/s (polarisable on free rotors for k < %.0f)'
                     % (nm, f, f * rJ, vinf_of_K(KU) / np.sqrt(s), 1 / s))
print('\n'.join(lines))
open('/home/claude/gkr/dossier_1240/V/v1c_lmc_hardy_out.txt', 'w').write('\n'.join(lines) + '\n')
