import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
a0=1.0; B=6*a0
D=lambda y: y*(np.sqrt(1+9*y*y)-3*y)
gN=lambda y: 2*B*(y-D(y))
gD=lambda y: B*D(y)
def yof(gb): return brentq(lambda y: gN(y)-gb, 1e-12, 1e8, xtol=1e-15, rtol=1e-14)
def dP_N(gb):  # int_0^gb gD dgN
    yb=yof(gb)
    f=lambda y: gD(y)*(gN(y+1e-7*max(y,1e-9))-gN(y-1e-7*max(y,1e-9)))/(2e-7*max(y,1e-9))
    return quad(f,0,yb,limit=400,epsabs=0,epsrel=1e-11)[0]
def dP_T(gb):  # int_0^g gD dg_T
    yb=yof(gb); g=lambda y:B*(2*y-D(y))
    f=lambda y: gD(y)*(g(y+1e-7*y)-g(y-1e-7*y))/(2e-7*y)
    return quad(f,0,yb,limit=400,epsrel=1e-11)[0]
for gb in [1e-3,1e-2,0.1,1,10,100]:
    yb=yof(gb); d=gD(yb)
    r=[(np.sqrt(gb**2+2*P)-gb)/d for P in (dP_N(gb),dP_T(gb))]
    print(gb, d, r, np.sqrt(4*d/3))
