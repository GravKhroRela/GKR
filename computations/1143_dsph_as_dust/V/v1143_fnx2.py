"""Fornax: core size / concentration needed to match sigma_obs, and the energy that coring costs."""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1143/V")
import numpy as np
import v1143 as m

R = m.read['Fornax']; L = m.lvdb['Fornax']
M200 = R['M200']*1e9; a = R['R12']; Ms = R['Mstar']*1e6
lines = []
def W_of(Mf, rmax):
    rr = np.logspace(-4, np.log10(rmax), 4000)
    M = np.array([Mf(r) for r in rr]); dM = np.gradient(M, rr)
    return -np.trapezoid(m.G*M*dM/rr, rr)
Esn = Ms/0.6/100*1e51
for dc in (0.0, -0.1, -0.2):
    h0 = m.NFW.from_M200(M200, m.c_dm14(M200, dlog=dc))
    for eta in (1.75, 3.0, 5.0):
        rc = eta*a
        Mf = lambda r: h0.M(r)*np.tanh(r/rc) + Ms*r**3/(r**2+a**2)**1.5
        s = m.jeans_sigma(Mf, a, 0.0)[2]
        Md = lambda r: h0.M(r)*np.tanh(r/rc)
        rho150 = (Md(0.15*1.0001)-Md(0.15*0.9999))/(0.0002*0.15)/(4*np.pi*0.15**2)
        dE = 0.5*(W_of(Md, 14.3) - W_of(h0.M, 14.3))*m.ERG_PER_MSUN_KMS2
        lines.append(f"dlog c={dc:+.1f} eta={eta}: sigma<3Rh={s:.2f} (obs 12.1) rho150={rho150/1e8:.2f}e8 (obs 0.79) DeltaE={dE:.2e} erg eps={dE/Esn:.4f}")
for l in lines: print(l)
open('sortie_v1143_fnx2.txt','w').write('\n'.join(lines)+'\n')
