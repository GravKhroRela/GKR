import sys; sys.path.insert(0,'computations/843_gauss_edge/V')
import numpy as np
from v843 import *
print("--- fine scan : log M*, crossings (R/R200), min M_ph/M_real over [0.01 ; 3] R200 ---")
for lm in np.arange(9.9,10.61,0.02):
    Ms=10**lm; Mb=1.3*Ms; H=halo(Mb); RG,info=R_G(Mb,H)
    r=np.geomspace(0.01,3,2000)*H.R200; q=M_loi(r,Mb)/(Mb*MS+H.M(r))
    print(f" log M*={lm:6.3f} passages={[round(x/H.R200,4) for x,s in info['cr']]} min ratio={q.min():.4f} a r={r[q.argmin()]/H.R200:.3f} R200")
for lm in (9.4,10.45,10.7,10.9):
    Mb=1.3*10**lm; H=halo(Mb); RG,info=R_G(Mb,H)
    print(f"D3 logM*={lm}: passages R/R200 = {[round(x/H.R200,4) for x,s in info['cr']]}, en kpc {[round(x/KPC,1) for x,s in info['cr']]}")
