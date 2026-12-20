#!/usr/bin/env python3
# 1259 / V : P2 restreint à v = sig* : nombre C/g exigé par la fenêtre 1247, et liste des C/g « BCS » essayés
import math, itertools
kpc=3.0857e19; Mpc=1e3*kpc; H0=67.4e3/Mpc; sig=248e3
Ku=4e29; Pi0=3.45e-15; ell=math.sqrt(Ku/Pi0)
r = ell*H0/sig
print(f"ell H0/sig* (k=1) = {r:.4f} ; fenêtre k in [0.125,0.42] -> C/g in [{r*math.sqrt(0.125):.4f}, {r*math.sqrt(0.42):.4f}]")
C={"1/pi":1/math.pi,"1/(2pi1.764)":1/(2*math.pi*1.764),"sqrt(7z3/20)/(2pi1.764)":math.sqrt(7*1.2020569/20)/(2*math.pi*1.764),"1/sqrt2":2**-0.5,"1":1.0}
g={"1":1,"3/2":1.5,"3":3,"2pi":2*math.pi,"3*1.764":3*1.764}
lo,hi=r*math.sqrt(0.125),r*math.sqrt(0.42)
n=0;hits=[]
for (cn,cv),(gn,gv) in itertools.product(C.items(),g.items()):
    x=cv/gv; n+=1
    k=(x/r)**2
    flag = "FENETRE" if lo<=x<=hi else ""
    if flag: hits.append((cn,gn,x,k))
    print(f"  C={cn:24s} g={gn:8s} C/g={x:.4f} -> k={k:.3f} {flag}")
print(f"{len(hits)}/{n} couples (C,g) dans la fenêtre ; probabilité log-uniforme d'y tomber sur [0.01,1] : {math.log(hi/lo)/math.log(100):.3f}")
