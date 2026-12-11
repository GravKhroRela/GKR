"""Branch B (illustrative): centre forced non-polarisable, charge = inherited NFW-like dust (no contraction)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from v1141 import Galaxy, G

H0, Om = 0.0674, 0.315
Hz = H0 * np.sqrt(Om * (1 + 5.102) ** 3 + 1 - Om)
m = lambda x: np.log(1 + x) - x / (1 + x)
lines = []
for Mh, c in [(3e11, 4), (1e12, 4)]:
    R200 = (G * Mh / (100 * Hz ** 2)) ** (1 / 3); rs = R200 / c
    for BT, fg in [(0, 0), (0.35, 0), (0.35, 0.4), (0, 0.6)]:
        gal = Galaxy(BT=BT, fg=fg)
        R = np.linspace(0.05, 20, 1200)
        gh = G * Mh * m(R / rs) / m(c) / R ** 2
        g = gal.gb(R) + gh
        V = np.sqrt(R * g)
        eps = V.max() / np.sqrt(G * gal.Md / gal.Rd)
        R22 = 2.2 * gal.Rd
        i = np.argmin(abs(R - R22))
        fd = gal.g_disc(R[i:i+1])[0] / g[i]
        lines.append(f'Mh={Mh:.0e} c={c} B/T={BT} fg={fg}: eps={eps:.3f} fd(2.2Rd)={fd:.2f} f_halo(2.2Rd)={gh[i]/g[i]:.2f}')
print('\n'.join(lines)); open('out_v1141c.txt', 'w').write('\n'.join(lines) + '\n')
