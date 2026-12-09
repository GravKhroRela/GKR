import numpy as np
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
m=lambda x: np.log(1+x*x)+2*np.log(1+x)-2*np.arctan(x)   # M=pi rho0 r0^3 m(x)
g=lambda x: np.pi*m(x)/x**2                                  # g/(G rho0 r0)
print("M(r0)/(rho0 r0^3)=",np.pi*m(1)," g(r0)/(G rho0 r0)=",g(1))
r=minimize_scalar(lambda x:-g(x),bounds=(0.1,10),method='bounded'); print("g max at x=",r.x," value",g(r.x))
col=2*quad(lambda z:1/((1+z)*(1+z*z)),0,np.inf)[0]; print("central column / rho0 r0 =",col)
mean_sig=lambda x: np.pi*m(x)/(np.pi*x*x)  # mean 3D-enclosed mass / pi r^2
G=4.30091e-3 # pc (km/s)^2 / Msun
kms2_per_pc_to_SI=1e6/3.0857e16
for a0 in (1.132e-10,1.2e-10):
    SigM=a0/(2*np.pi*G*kms2_per_pc_to_SI)
    rr=141.0
    print(f"a0={a0}: a0/2piG={SigM:.1f} Msun/pc2; Donato 141 -> g_h(r0)={g(1)*rr/SigM/(2*np.pi):.3f} a0, g_h,max={g(r.x)*rr/SigM/(2*np.pi):.3f} a0; ceiling a0 -> rho0r0={SigM*2*np.pi/g(r.x):.0f}")
