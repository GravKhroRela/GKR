"""1286 — G2 : chauffage du vide par la charge thermique (contact sur chaque quantum)."""
import numpy as np
eV=1.602e-19; c=2.998e8; Msun=1.989e30; kpc=3.0857e19; mc2=3.0; m=mc2*eV/c**2
for s in [50,100,150]:
    E=0.5*mc2*(s*1e3/c)**2*1e6
    for D in [1.8,4.3]: print("s=%d km/s, Delta=%.1f µeV : paires sous g_b=%.1e a0"%(s,D,(E/D)**2))
for rho in [1e3,1e5,1e7]:
    for a in [0.24e-9,0.97e-9]:
        n=rho*Msun/kpc**3/m; print("rho=%.0e a_BF=%.2f nm : %.1e collisions/s par constituant"%(rho,a*1e9,n*4*np.pi*a**2*1e5))
pF=np.array([0.06,0.09]); print("recul pour 2 p_F : %s meV ; masse statique requise ~ %s eV"%((2*pF)**2/(2*2.75)*1e3,(pF)**2/(2*3e-6)))
