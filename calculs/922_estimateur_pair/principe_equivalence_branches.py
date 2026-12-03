# Dossier 922 — rapport masse grave / masse inerte des deux branches sous le verrouillage (horloge statique).
import numpy as np
from scipy.optimize import brentq
def roots(g,Q,Phi,k):
    K=lambda w:(1-2*Phi)*w*w+g*((1-Phi)*w-Q)**2-(1+2*Phi)*k*k-1
    return brentq(K,0.01,5), brentq(K,-5,-0.01)
for g in [0.1,1e-3,1e-6,1e-7]:
    out=[]
    for br in (0,1):
        E0=abs(roots(g,1,0,0)[br]); h=1e-6
        dPhi=(abs(roots(g,1,h,0)[br])-E0)/h; kk=1e-4; M=kk*kk/(2*(abs(roots(g,1,0,kk)[br])-E0))
        out.append(dPhi/M)
    print(f"gamma={g:g}: branche verrouillée mg/mi={out[0]:.6f} ; branche opposée mg/mi={out[1]:.6f} ; (1-g)/(1+g)={(1-g)/(1+g):.6f}")
