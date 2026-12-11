import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from law import *
from model import A0
q=np.linspace(0.01,0.999,50)*A0
dU=np.gradient(U1(q),q)
print('max |U1-(q+V)|/U1 :',np.max(np.abs(dU-(q+Vprime(q)))/dU)[()] if False else np.max(np.abs(dU-(q+Vprime(q)))/dU))
print('U1(a0)/a0^2',U1(A0)/A0**2, 13/6)
print('series',U1(0.01*A0)/((0.01*A0)**2/2+(0.01*A0)**3/(3*A0)))
g=np.logspace(-3,3,7)*A0; print('roundtrip',np.max(np.abs(Vprime(q_of_g(g))/g-1)))
print('A0',A0,'sig*^2/a0',SIGSTAR**2/A0,'12/13 sig^2/a0',12/13*SIGSTAR**2/A0,'PEN/sig2',PEN/SIGSTAR**2)
