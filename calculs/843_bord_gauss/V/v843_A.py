import sys; sys.path.insert(0,'calculs/843_bord_gauss/V')
import numpy as np
from v843 import *
def show(lab, Mb, H):
    RG, info = R_G(Mb, H)
    cr = ", ".join(f"{x/KPC:.1f} kpc ({x/H.R200:.4f} R200, signe apres {s:+d})" for x,s in info['cr'])
    print(f"{lab}: log Mb={np.log10(Mb):.3f} log M200={np.log10(H.M200):.4f} c={H.c:.3f} R200={H.R200/KPC:.1f} kpc | signe interieur {info['sign_in']:+d}, exterieur {info['sign_out']:+d} | passages : {cr or 'aucun'}")
    print(f"     => R_G = {RG/KPC:.1f} kpc, R_G/R200 = {RG/H.R200:.4f}")
    for q in (0.01,0.1,0.3,0.5,1,2):
        r=q*H.R200; print(f"       r={q:5.2f} R200 : M_ph/M_reel = {M_loi(np.array([r]),Mb)[0]/(Mb*MS+H.M(np.array([r]))[0]):.4f}")
print("=== Partie A : halo 838 (M*=Mb/1,3, Moster z=0, c DM, R200 sur rho_c(0)) ===")
show("KiDS moyenne logMgal=10,69", 10**10.69, halo(10**10.69))
for d in (-0.2,0.2): show(f"KiDS {10.69+d:.2f}", 10**(10.69+d), halo(10**(10.69+d)))
for lm in (9,10,10.5,11):
    Ms=10**lm; show(f"log M*={lm}", 1.3*Ms, halo(1.3*Ms))
print("\n--- balayage R_G/R200 (Mb = 1,3 M*) ---")
for lm in np.arange(7.0,11.81,0.2):
    Ms=10**lm; H=halo(1.3*Ms); RG,info=R_G(1.3*Ms,H)
    print(f" log M*={lm:5.2f} log M200={np.log10(H.M200):6.3f} R_G/R200={RG/H.R200:.4f} R_G={RG/KPC:8.1f} kpc  n_passages={len(info['cr'])} signes in/out {info['sign_in']:+d}/{info['sign_out']:+d}")
