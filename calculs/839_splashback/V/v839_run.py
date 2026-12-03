import sys
sys.path.insert(0, 'calculs/839_splashback/V')
import numpy as np
from v839 import *

print("=== R_sp pour la galaxie KiDS moyenne (log M_gal = 10,69, z = 0,22, halo 838 : M200c sur rho_c(0)) ===")
Mg = 10**10.69; H = halo(Mg)
print(f"log M200c = {np.log10(H.M200):.4f}, c = {H.c:.3f}, R200c = {H.R200/KPC:.2f} kpc, Om(0,22) = {Om_z(0.22):.4f}")
r2m = R200m_of(H, 0.22)
print(f"R200m = {r2m/KPC:.2f} kpc (R200m/R200c = {r2m/H.R200:.4f})")
for gl, g in GAM.items():
    rs = Rsp_of(H, 0.22, g)
    print(f"  Gamma = {gl:4s} : R_sp/R200m = {rs/r2m:.4f}  R_sp = {rs/KPC:.1f} kpc  R_sp/R200c = {rs/H.R200:.4f}")
# variante de lecture : halo defini sur rho_c(0,22)
H2 = vb.NFW(H.M200, 10**vb.logc_DM14(H.M200, 0.22), vb.rhoc_z(0.22))
r2m2 = R200m_of(H2, 0.22)
print(f"variante (R200c sur rho_c(0,22), c DM14(z)) : R200c = {H2.R200/KPC:.1f} kpc, R200m = {r2m2/KPC:.1f} ; R_sp/R200c(G=0,5/1,5/3) = "
      + " / ".join(f"{Rsp_of(H2, 0.22, g)/H2.R200:.4f}" for g in GAM.values()))

for gl, g in GAM.items():
    print(f"\n=== PARTIE A, Gamma = {gl} ===")
    res = partA(g)
    print(" principal : f_sat sur le modele total (1h + 2h), R > 0,3 Mpc")
    printA(res)
    print(" variante : f_sat sur le seul terme a un halo")
    printA(res, suffix=('1h',))

print("\n=== PARTIE B ===")
for z in (0.0, 0.22):
    for gl, g in GAM.items():
        eb, ws, M, e, F = partB(z, g)
        print(f" z = {z}, Gamma = {gl} : eps_bar = {eb:+.5f} ; poids int n M F dM / rho_m = {ws:.4f} ; <eps> pondere = {eb/ws:+.4f}")
        if gl == '1,5':
            for lm in np.arange(10.5, 13.01, 0.5):
                ee, FF, rr = eps_of_M(10**lm, z, g)
                print(f"     log M = {lm:5.2f} : eps = {ee:+.4f}  F = {FF:.4f}  R_sp/R200c = {rr:.4f}")
            for a, b2 in [(10.5, 11.5), (11.5, 12.0), (12.0, 12.5), (12.5, 13.0)]:
                eb2, ws2, *_ = partB(z, g, a, b2)
                print(f"     tranche [{a},{b2}] : eps_bar = {eb2:+.5f} ; <eps> = {eb2/ws2:+.4f}")
            # masse ou eps change de signe
            ms = M[np.where(np.diff(np.sign(e)) != 0)[0]] if np.any(np.diff(np.sign(e)) != 0) else []
            print("     changement de signe de eps vers log M =", [f"{np.log10(x):.2f}" for x in ms])

print("\n=== PARTIE C (SPARC, M* = 0,5 L, Moster z = 0, R_sp a z = 0) ===")
for gl, g in GAM.items():
    nin, ntot, go, worst, ng, nL = partC(g)
    print(f" Gamma = {gl} : points dans R_sp = {nin}/{ntot} = {100*nin/ntot:.3f} % ; galaxies avec un point hors R_sp : {go}/{ng} (table : {nL})")
    print("   plus grands Rmax/R_sp :", "; ".join(f"{w[1]} {w[0]:.3f} (Rmax {w[2]:.1f}, Rsp {w[3]:.1f} kpc, logM* {w[4]:.2f})" for w in worst[:4]))
