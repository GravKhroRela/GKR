import sys; sys.path.insert(0,'computations/839_splashback/V')
import numpy as np
from v839 import *
for z in (0.0, 0.22, 0.5, 1.0):
    eb, ws, M, e, F = partB(z, 1.5)
    ok = np.abs(e) <= 0.07
    # intervals
    iv=[]; i=0
    while i < len(M):
        if ok[i]:
            j=i
            while j+1<len(M) and ok[j+1]: j+=1
            iv.append((np.log10(M[i]),np.log10(M[j]))); i=j+1
        else: i+=1
    print(f"z={z}: eps_bar={eb:+.4f}, max eps={e.max():+.3f} a logM={np.log10(M[e.argmax()]):.2f}, min={e.min():+.3f} ; |eps|<=0.07 over logM :", ", ".join(f"[{a:.2f},{b:.2f}]" for a,b in iv))
# KiDS masses : eps for M_gal = 10^10.69 at z=0.22
Mg=10**10.69; H=halo(Mg); Rsp=Rsp_of(H,0.22,1.5)
print("mean KiDS galaxy, z=0.22 : M_ph/M_LCDM(R_sp)-1 =", M_loi(np.array([Rsp]),Mg)[0]/(Mg*MS+H.M(np.array([Rsp]))[0])-1)
