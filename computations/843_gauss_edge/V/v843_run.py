import sys; sys.path.insert(0,'computations/843_gauss_edge/V')
import numpy as np
import v843
from v843 import *
lect = sys.argv[1] if len(sys.argv)>1 else 'ext'
v843.LECTURE = lect
print("edge reading :", lect)

def printB(res, suf=()):
    for lab, sls in (('D1',['entier']),('D2',['entier','R<=0,3']),('D3',['entier','R<=0,3'])):
        for sl in sls:
            for bl in ('bST','b0'):
                g = lambda fs,m: res[(lab,sl,bl,fs,m)+suf]
                print(f"  {lab} {sl:7s} {bl:3s} | G(1)={g(1.0,'G'):8.2f} L(1)={g(1.0,'L'):8.2f} Lam(1)={g(1.0,'Lam'):8.2f} | G(1,3)={g(1.3,'G'):8.2f} L(1,3)={g(1.3,'L'):8.2f} Lam(1,3)={g(1.3,'Lam'):8.2f}"
                      f" | G1-L1={g(1.0,'G')-g(1.0,'L'):+8.2f} G13-L1={g(1.3,'G')-g(1.0,'L'):+8.2f} G13-L13={g(1.3,'G')-g(1.3,'L'):+8.2f}")

if 'B' in sys.argv[2:] or len(sys.argv)<3:
    print("\n=== PARTIE B ===")
    res = partB()
    print(" main : f_sat on the total model (R > 0.3 Mpc)"); printB(res)
    print(" variant : f_sat on the one-halo term only"); printB(res, ('1h',))
    for d in (-0.2, 0.2):
        r2 = partB(dlm=d)
        for bl in ('bST','b0'):
            g=lambda fs,m: r2[('D1','entier',bl,fs,m)]
            print(f"  D1 logM={10.69+d:.2f} {bl}: G(1)={g(1.0,'G'):.2f} L(1)={g(1.0,'L'):.2f} G-L={g(1.0,'G')-g(1.0,'L'):+.2f} ; G(1,3)={g(1.3,'G'):.2f} L(1,3)={g(1.3,'L'):.2f} G13-L1={g(1.3,'G')-g(1.0,'L'):+.2f} G13-L13={g(1.3,'G')-g(1.3,'L'):+.2f}")

if 'C' in sys.argv[2:] or len(sys.argv)<3:
    print("\n=== PARTIE C ===")
    for mode in ('last','max'):
        nin, ntot, go, rows, nob, ng, nobp = partC(mode)
        print(f" M_b {mode}: points within R_G = {nin}/{ntot} = {100*nin/ntot:.3f} % (edgeless galaxies counted inside : {len(nob)} gal., {nobp} pts) ;"
              f" edgeless counted outside : {100*(nin-nobp)/ntot:.3f} % ; galaxies with one point outside R_G : {go}/{ng}")
        print("   edgeless :", "; ".join(f"{x[0]} (logMb {np.log10(x[1]) if x[1]>0 else -1:.2f}, in/out {x[2]:+d}/{x[3]:+d})" for x in nob))
        print("   worst Rmax/R_G :")
        for w in rows[:12]:
            print(f"     {w[1]:12s} Rmax/R_G={w[0]:.3f} Rmax={w[2]:.1f} R_G={w[3]:.1f} kpc logMb={w[4]:.2f} logM*={w[5]:.2f} logM200={w[6]:.2f} R_G/R200={w[7]:.3f} hors={w[8]}/{w[9]}")
        rg = np.array([w[7] for w in rows if np.isfinite(w[3])])
        print(f"   R_G/R200 SPARC : min {rg.min():.3f} median {np.median(rg):.3f} max {rg.max():.3f}")
