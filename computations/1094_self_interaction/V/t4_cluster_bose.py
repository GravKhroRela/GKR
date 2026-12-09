"""Consistency check (V, 1094): occupation number f in a cluster core, and effective
sigma/m*(1+f) if the same Bose enhancement were applied to cluster bounds."""
import numpy as np
from t134_numbers import f_occ, sigma_over_m, cm2g, Msun, kpc, G, H0
rho_crit = 3*H0**2/(8*np.pi*G)
M200, cc = 1e15*Msun, 5.
r200 = (3*M200/(4*np.pi*200*rho_crit))**(1/3); rs = r200/cc
rho_s = M200/(4*np.pi*rs**3*(np.log(1+cc)-cc/(1+cc)))
kap = 2.3e-9
for r in [50, 100, 200]:
    x = r*kpc/rs; rho = rho_s/(x*(1+x)**2)
    for m in [1e-3, 0.66, 1.05]:
        f = f_occ(rho, m, s=1.0e6)
        sm = sigma_over_m(kap, m)/cm2g
        print(f"cluster r={r} kpc rho={rho*(kpc/1e3)**3/Msun:.2e} Msun/pc3 m={m} eV: f={f:.2e}, sigma/m={sm:.2e}, sigma/m*(1+f)={sm*(1+f):.2e} cm2/g")
