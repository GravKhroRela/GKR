"""Fornax: Jeans sigma in coreNFW (Read+2016, n=1, r_c=1.75 R12) and needed M200 for cusp."""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1143/V")
import numpy as np
import v1143 as m

R = m.read['Fornax']; L = m.lvdb['Fornax']
M200 = R['M200']*1e9; a = R['R12']; Ms = R['Mstar']*1e6
h0 = m.NFW.from_M200(M200, m.c_dm14(M200))
rc = 1.75*a
lines = []
for nexp in (1.0, 0.5):
    for beta in (0.0, 0.5):
        Mf = lambda r: h0.M(r)*np.tanh(r/rc)**nexp + Ms*r**3/(r**2+a**2)**1.5
        g, i_, a3, sr = m.jeans_sigma(Mf, a, beta)
        lines.append(f"coreNFW n={nexp} beta={beta}: glob={g:.2f} <3Rh={a3:.2f} @Rh={sr:.2f} obs={L['sig']}")
# cuspy NFW with DM14 c: which M200 reproduces sigma_obs?
from scipy.optimize import brentq
def s(M):
    h = m.NFW.from_M200(M, m.c_dm14(M))
    return m.jeans_sigma(lambda r: h.M(r)+Ms*r**3/(r**2+a**2)**1.5, a, 0.0)[2]
Mfit = brentq(lambda M: s(M)-L['sig'], 1e8, 2e10, xtol=1e6)
hf = m.NFW.from_M200(Mfit, m.c_dm14(Mfit))
lines.append(f"cusp NFW reproducing sigma_obs: M200={Mfit:.3e} (Read pre-infall {M200:.2e}); rho150={hf.rho(0.15)/1e8:.2f}e8 slope={hf.slope(0.15):.2f}")
# sensitivity of energy to r_c
for l in lines: print(l)
open('sortie_v1143_fnx.txt','w').write('\n'.join(lines)+'\n')
