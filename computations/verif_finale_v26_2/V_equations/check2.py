import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
a0=1.0;B=6.0
D=lambda y: y*(np.sqrt(1+9*y*y)-3*y)
def g_of_b(b):
    y=brentq(lambda y:2*B*(y-D(y))-b,0,1e6); return B*(2*y-D(y))
# bounds sqrt(a0 b)+5/8 b < g < sqrt(a0 b)+b
ok=True
for b in np.logspace(-8,6,400):
    g=g_of_b(b); lo=np.sqrt(b)+5/8*b; hi=np.sqrt(b)+b
    if not (lo<g<hi): ok=False; print("bound fail",b,g,lo,hi)
print("bounds ok",ok)
# next coefficient: (g - sqrt(b) - 5/8 b)/b^1.5
for b in [1e-4,1e-5,1e-6]:
    g=g_of_b(b); print("c2",(g-np.sqrt(b)-5/8*b)/b**1.5, 5/128)
# lensing ESD for point mass M=1, G=1, a0=1 -> rM=1
G=1;M=1
def Mtot(r): return g_of_b(G*M/r**2)*r**2/G
def rho(r,h=1e-5):
    return (Mtot(r*(1+h))-Mtot(r*(1-h)))/(2*h*r)/(4*np.pi*r*r)
# projected mass within R: Mtot(R) + int_R^inf 4pi r^2 rho (1 - sqrt(1-R^2/r^2)) dr  (point mass at centre included via Mtot)
def Mproj(R,rmax=1e5):
    f=lambda r: 4*np.pi*r*r*rho(r)*(1-np.sqrt(1-(R/r)**2))
    v=quad(f,R,rmax,limit=400)[0]
    return Mtot(R)+v
def Sigma(R,rmax=1e5):
    f=lambda r: 2*rho(r)*r/np.sqrt(r*r-R*R)
    return quad(f,R*(1+1e-9),rmax,limit=400)[0]
Vf2=np.sqrt(G*M*a0)
for R in [20.,50.]:
    # truncate: subtract the SIS contribution beyond rmax analytically for Mproj; use Sigma via deriv
    h=1e-3
    Mp=Mproj(R); Mp2=Mproj(R*(1+h)); Mp1=Mproj(R*(1-h))
    Sig=(Mp2-Mp1)/(2*h*R)/(2*np.pi*R)
    # correct for truncation at rmax: SIS beyond rmax contributes ~ Vf2/G*(rmax - sqrt(rmax^2-R^2))... small
    dS=Mp/(np.pi*R*R)-Sig
    print("R",R,"DeltaSigma - M/piR2 =",dS-M/(np.pi*R*R), " article RHS:",Vf2/(4*G*R)+5*M/(8*np.pi*R*R)," alt (-3/8):",Vf2/(4*G*R)-3*M/(8*np.pi*R*R), " total-form:",Vf2/(4*G*R)+5*M/(8*np.pi*R*R)-M/(np.pi*R*R))
