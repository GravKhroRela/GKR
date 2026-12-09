# Study 1094, E: simple self-interaction lambda4|Psi|^4 of the condensate.
# T2: linear growth of dark-matter perturbations with the mean-field pressure c_s^2 = 4 pi G kappa_eq rho_c
#     (flat radiation + matter + Lambda background), transfer ratio and half-mode versus kappa_eq;
#     WDM 5.3 keV half-mode from the Viel et al. (2005) fit.
# T3: sigma/m = 8 pi a^2 / m with a = kappa_eq G m^3 / hbar^2.
# T4: radius where one collision happens per Hubble time in a singular isothermal charge (no Bose factor).
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
G=6.674e-11; c=2.998e8; hbar=1.054571817e-34; eV=1.78266192e-36; kpc=3.0857e19; Mpc=3.0857e22
h=0.674; H0=100*h*1e3/Mpc
oc, ob = 0.12/h**2, 0.022/h**2; om=oc+ob; orad=om/3400.0; ol=1-om-orad
rho_crit0=3*H0**2/(8*np.pi*G)
H=lambda a: H0*np.sqrt(orad/a**4+om/a**3+ol)
dlnH=lambda a: (-4*orad/a**4-3*om/a**3)/(2*(orad/a**4+om/a**3+ol))
Oc=lambda a: oc/a**3/(orad/a**4+om/a**3+ol)

def growth(k_Mpc, kappa_kpc2, a_end=1.0):
    k=k_Mpc/Mpc; kap=kappa_kpc2*kpc**2
    a_in=brentq(lambda a: a*H(a)/c - k, 1e-12, 1.0)
    def rhs(lna, y):
        a=np.exp(lna); d, dp = y
        cs2=4*np.pi*G*kap*oc*rho_crit0/a**3
        return [dp, -(2+dlnH(a))*dp + 1.5*Oc(a)*d - cs2*(k/a)**2/H(a)**2*d]
    s=solve_ivp(rhs,[np.log(a_in),np.log(a_end)],[1.0,1.0],rtol=1e-7,atol=1e-10,method='LSODA')
    return s.y[0,-1]

def sig_m(kap_kpc2, m_eV):
    m=m_eV*eV; a=kap_kpc2*kpc**2*G*m**3/hbar**2; return 8*np.pi*a**2/m*10.0   # cm^2/g

if __name__ == '__main__':
    for kap in (0.1, 1e-2, 1e-3, 1e-4, 3e-5):
        ks=np.geomspace(0.05,300,60); Ts=np.array([abs(growth(k,kap)/growth(k,0.0)) for k in ks])
        i=np.argmax(Ts**2<0.5); print(kap, ks[i]/h, 'h/Mpc half-mode')
    nu=1.12; alpha=0.049*5.3**-1.11*(h/0.7)**1.22
    print('WDM 5.3 keV half-mode', (0.5**(-nu/10)-1)**(1/(2*nu))/alpha, 'h/Mpc')
