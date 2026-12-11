"""Global Sersic index of the bulge+disc decompositions (projected, 0.1-3 R_e, log fit)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import curve_fit
from scipy.special import gammaincinv
from v1141 import Galaxy, disc_Sigma, hern_Sigma_proj

def logsersic(R, lSe, Re, n):
    b = gammaincinv(2 * n, 0.5)
    return lSe - b * ((R / Re) ** (1 / n) - 1) / np.log(10)

lines = []
for BT, Reb in [(0, .6), (.2, .6), (.2, 1.), (.35, .6), (.35, 1.), (.5, .6), (.5, 1.)]:
    g = Galaxy(BT=BT, Reb=Reb)
    R = np.geomspace(0.26, 7.8, 60)
    S = disc_Sigma(R, g.Mds, g.Rds) + (hern_Sigma_proj(R, g.Mb_bul, g.a) if BT > 0 else 0)
    p, _ = curve_fit(logsersic, R, np.log10(S), p0=[np.log10(S[30]), 2.6, 2], bounds=([0, 0.3, 0.3], [20, 20, 10]), maxfev=20000)
    lines.append(f'B/T={BT} Reb={Reb}: fitted n={p[2]:.2f}, Re_fit={p[1]:.2f} kpc')
print('\n'.join(lines)); open('out_v1141d.txt', 'w').write('\n'.join(lines) + '\n')
