"""Q1: r_ex (law charge = domain inventory up to the 12.55 rhobar wall), Kravtsov x1 and x2; with/without hot CGM."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1142/V")
from lib1142 import *
MBS = [3e9, 1e10, 3e10, 6e10, 1e11]
print("# Mb  fac  M*  M200  c  R200  Rwall  Mdom  Mdom/Mb  r_ex   (kpc, Msun)")
for fac in (1, 2):
    for Mb in MBS:
        h = Inv(Mb, fac)
        print(f"{Mb:.0e} x{fac} {H.Mstar_of_Mb(Mb):.2e} {h.M200:.3e} {h.c:5.2f} {h.R200:6.1f} {h.Rw:6.1f} {h.Mdom:.3e} {h.Mdom/Mb:6.1f} {h.rex:6.1f}")
# fac needed to reproduce the article's r_ex (250 / 260 / 450-540 kpc for 3e9 / 3e10 / 1e11)
print("\n# factor on M200 needed for the article's r_ex")
for Mb, rt in [(3e9, 250), (3e10, 260), (1e11, 450), (1e11, 540), (6e10, 360)]:
    f = brentq(lambda x: Inv(Mb, x).rex - rt, 0.3, 30)
    print(f"Mb={Mb:.0e} r_ex={rt}: M200 x {f:.2f}")
# Milky Way: Mb ~ 6e10 (McGaugh 2016-like) 
print("\n# KiDS bins (programme M_b), x1/x2, without and with hot CGM (f_CGM of 882)")
for lm, fc in zip(LMB, FCGM):
    for fac in (1, 2):
        a = Inv(10**lm, fac); b = Inv(10**lm, fac, fc)
        print(f"logMb={lm} x{fac}: M200={a.M200:.2e} R200={a.R200:5.0f} Rw={a.Rw:5.0f} Mdom={a.Mdom:.2e} r_ex={a.rex:6.1f} | CGM M={b.Mcgm_tot:.2e} ({b.Mcgm_tot/10**lm:.2f} Mb) r_ex={b.rex:6.1f}")
