# Study 1088, E: size of the change when R_H -> infinity (charge polarisation mean subtracted over R_H)
import numpy as np, json, os
from scipy.optimize import brentq
G = 4.30091e-6; a0 = 1.132e-10*3.0857e19/1e6
rho_crit = 2.775e11*0.7**2/1e9          # Msun/kpc^3
rho_c = 0.26*rho_crit
def dU1(p):
    s = np.sqrt(1 - p/a0); f = 4*(2+s)/(3*(1+s)**2); fp = -4*(3+s)/(3*(1+s)**3)
    return 2*p*(f - 0.5) - p**2*fp/(2*a0*s)
psi = lambda gb: brentq(lambda p: dU1(p) - p - gb, 0, a0*(1 - 1e-14))
out = {'rho_c_cosmic_Msun_kpc3': rho_c, 'rows': []}
for Mb in (1e9, 1e10, 1e11):
    for r in (50., 150., 300., 1000.):
        p = psi(G*Mb/r**2)
        for env in (1, 3, 10, 30):
            dp = 4*np.pi*G/3*(env - 1)*rho_c*r
            out['rows'].append(dict(Mb=Mb, r_kpc=r, env=env, psi_over_a0=p/a0, dp_over_psi=dp/p))
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'e1088.json'), 'w'), indent=1)
for row in out['rows']:
    if row['env'] in (3, 10, 30):
        print(f"Mb={row['Mb']:.0e} r={row['r_kpc']:6.0f} env={row['env']:3d}  dp/psi={100*row['dp_over_psi']:8.3f} %")
