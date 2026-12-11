"""Fraction of a cluster's dark mass inside the 1131 polarised centre r_p (if saturation were adopted),
relative to the mass inside typical lensing apertures. NFW, Duffy-like concentrations (assumed c=4-6)."""
import numpy as np
Gk=4.301e-6; H0=70.0; rho_c=3*(H0/1e3)**2/(8*np.pi*Gk)  # Msun/kpc^3 ((km/s/kpc)^2)
def nfw_m(r,M200,c):
    R200=(3*M200/(4*np.pi*200*rho_c))**(1/3); rs=R200/c
    f=lambda x: np.log(1+x)-x/(1+x)
    return M200*f(r/rs)/f(c), R200
for M200,rp in [(1e14,21),(2e14,25),(1e15,36),(1.5e15,40)]:
    for c in (4,6):
        mp,R=nfw_m(rp,M200,c); m100,_=nfw_m(100,M200,c); m250,_=nfw_m(250,M200,c)
        print(f"M200={M200:.1e} c={c} R200={R:.0f} kpc r_p={rp}: M(<r_p)={mp:.2e}  frac of M(<100)={mp/m100:.3f}  of M(<250)={mp/m250:.3f}")
