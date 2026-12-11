import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import quad
a0=1.0; B=6*a0
D=lambda y: y*(np.sqrt(1+9*y*y)-3*y)
G2=lambda y: y**3-((1+9*y*y)**1.5-1)/27
def U1(p):
    s=np.sqrt(1-p/a0); return p*p*(4*(2+s)/(3*(1+s)**2)-0.5)
dU=lambda p,h=1e-7: (U1(p+h)-U1(p-h))/(2*h)
print("U1(a0)",U1(a0),13/6)
for p in [1e-3,1e-2]:
    print("series",p,U1(p),p*p/2+p**3/3)
ps=np.linspace(0,0.999,2000); d2=np.gradient(np.gradient(U1(ps),ps),ps)
print("min U1''",d2[5:-5].min())
# rotor-form U1
def U1r(p):
    d=p/B; y=d/np.sqrt(1-6*d); return 2*B*B*(y*d+G2(y))-p*p/2
for p in [0.1,0.5,0.9]: print("U1 rotor vs closed",U1r(p),U1(p), "D(y)=d?",D((p/B)/np.sqrt(1-6*p/B)),p/B)
# G2' = -D
y=0.37; print("G2'",(G2(y+1e-6)-G2(y-1e-6))/2e-6,-D(y))
# parametric law vs t-form
for y in [0.05,0.3,2.0]:
    gN=2*B*(y-D(y)); g=B*(2*y-D(y)); q=g-gN
    t=1-np.sqrt(1-q/a0)
    print("gb t-form",gN,2*a0*t*t*(2-t)/(1-t)," U1'(q)-q",dU(q)-q," V'",2*q*((1-q/a0)**-0.5-1), "U1'(q)=g?",dU(q),g)
# max deviation from simple MOND
ys=np.logspace(-4,3,20000); gN=2*B*(ys-D(ys)); g=B*(2*ys-D(ys))
gs=gN/2+np.sqrt(gN**2/4+a0*gN)
print("max dev simple %",np.max(np.abs(g/gs-1))*100, "at gN/a0",gN[np.argmax(np.abs(g/gs-1))])
# 5/8 coefficient
x=1e-6; yy=brentq(lambda y:2*B*(y-D(y))-x,1e-9,1)
print("5/8:",(B*(2*yy-D(yy))-np.sqrt(a0*x))/x)
# U1* check
for y in [0.1,0.5,1.5]:
    g=B*(2*y-D(y)); p=B*D(y)
    Us=B*B*(2/27*((1+9*y*y)**1.5-1)-2*y**3-0.5*D(y)**2)
    print("U1*",Us,p*g-U1(p))
# eta relations / inequality
for eta in [0.01,0.1,1,10,100]:
    rr=(1+2*eta)*np.sqrt(eta/(1+4*eta)); print("eta",eta, rr-3/8<eta<rr, rr-eta)
# U1' values
print("U1'(0.8)",dU(0.8),"U1'(0.9)",dU(0.9),"U1(0.9)",U1(0.9),"tangent at 1.6",U1(0.9)+dU(0.9)*0.7,"U1(a0)+U1'(0.9)*0.6",13/6+dU(0.9)*0.6)
# units
G=4.30091e-6; A0=3493.
print("a0/4piG Msun/pc2",A0/(4*np.pi*G)/1e6,"a0/2piG",A0/(2*np.pi*G)/1e6)
c=299792458.; Mpc=3.0856775814913673e22
aa=c*c/(5252*Mpc)/np.sqrt(24); print("a0 SI",aa,"(km/s)^2/kpc",aa*Mpc/1e3/1e6)
f=lambda x: np.log(1+x*x)+2*np.log(1+x)-2*np.arctan(x)
r=minimize_scalar(lambda x: 4*x*x/f(x),bounds=(0.1,20),method='bounded')
print("Burkert min x",r.x,"rho0r0 max",A0/(4*np.pi*G)/1e6*r.fun)
# K_u -> Vinf
GSI=6.674e-11; print("Vinf",np.sqrt(2*GSI*4e29/(np.pi*248e3**2))/1e3)
# thresholds
cc=299792.458; r0=1.5*3e-6*cc**2/248**2; print("ratio prefactor",r0, r0/0.264, r0/(0.12/0.142*1))
print("Vs bound for Vh=200,220,240",[4*np.sqrt(2)*np.pi*248*16.5/v for v in (200,220,240)])
print("850:",248**2/(4.4*16.5))
