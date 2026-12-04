import sys, glob, os, numpy as np
from scipy.optimize import minimize_scalar, brentq
from scipy.stats import chi2 as CHI2
G=6.674e-11; Ms=1.989e30; pc=3.0857e16; kpc=1e3*pc; a0=1.132e-10; B=6.0
Wp=3.625e-14; lw=100*pc; sw=16/3*Wp*lw; fc=0.84; PaU=a0**2/(4*np.pi*G)
G2=lambda y: y**3-((1+9*y*y)**1.5-1)/27
Dl=lambda y: y*(np.sqrt(1+9*y*y)-3*y)
yd=lambda d: d/np.sqrt(1-6*d)
def glaw(gb):
    y=brentq(lambda y: 2*B*(y-Dl(y))-gb,0,1e8); return B*(2*y-Dl(y))
def Eeff1(gb,pc_):   # a0 units, 4piG=1
    if pc_>=1: return np.inf
    f=lambda q: 2*B*B*(yd((q+pc_)/B)*(q+pc_)/B+G2(yd((q+pc_)/B)))-(gb+pc_)*q-0.5*((q+pc_)**2+q*q)
    qmax=max(B/6-pc_-1e-12,0)
    if qmax<=0: return f(0.0)
    r=minimize_scalar(f,bounds=(0,qmax),method='bounded',options={'xatol':1e-14}); return min(r.fun,f(0.0))
def gcstar(gb):
    return brentq(lambda p: Eeff1(gb,p),1e-12,1-1e-9)

