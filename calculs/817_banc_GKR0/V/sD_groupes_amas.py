"""817-V partie D : 14 groupes de Gastaldello (modele 813, mu = 0, selection M_loi/M_D < 0,8 ; R in [10 kpc ; r_D])
et 12 amas X-COP (modele 816 : NFW, gaz 0,15 M_NFW, condensat 0,85 M_NFW ; R in [10 kpc ; R200]) ; l_w = 100 pc.
Critere GKR-0 : f = [dP - g_b p_c]/4piG - 2 sigma_w/R > 0 avec p_c <= g_D. Fige = aucun point ne tient."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from base817 import *

NPT = 4000; LW = 100.0


def bilan(Rm, gb, pc, lw=LW):
    f, dP, gD = f_crit(Rm, gb, pc, lw)
    hold = (f > 0).any()
    ngd = int((pc > gD).sum()); nf = int(((pc <= gD) & ~(f > 0)).sum())
    cause = "-" if hold else ("p_c > g_D partout" if ngd == len(Rm) else f"mixte : p_c>g_D sur {ngd}, f<=0 sur {nf}")
    return hold, np.min(pc / gD), np.min(pc / (dP / gb)), cause


GA = 'donnees/donnees_web/gastaldello07_table4.csv'
L = [l.strip() for l in open(GA) if l.strip() and not l.startswith('#')]; hd = L[0].split(',')
print("=== Groupes de Gastaldello (813, mu = 0), l_w = 100 pc ===")
print(" nom          M_loi/M_D sel | fige | min p_c/g_D  min p_c/g_c* | cause | [l_w -> 0 : fige ?]")
nsel = nfig = 0
for l in L[1:]:
    v = dict(zip(hd, l.split(',')))
    c = float(v['c_D']); rD = float(v['r_D_kpc']); MD = float(v['M_D_1e13']) * 1e13
    fg = float(v['fgas_D']); LK = float(v['LK_1e11']) * 1e11
    Mbd = fg * MD + LK
    gN = G * Mbd * MSUN / (rD * KPC)**2
    Mloi = g_law(gN)[0] * (rD * KPC)**2 / G / MSUN
    sel = Mloi / MD < 0.8
    R = np.geomspace(10, rD, NPT); rs = rD / c
    MN = MD * mnfw(R / rs) / mnfw(c); MH = LK * R**2 / (R + 5.0)**2
    Rm = R * KPC
    gb = G * (MH + fg * MN) * MSUN / Rm**2
    pc = G * (1 - fg) * MN * MSUN / Rm**2
    hold, a, b, cause = bilan(Rm, gb, pc)
    hold0 = bilan(Rm, gb, pc, 1e-6)[0]
    if sel:
        nsel += 1; nfig += (not hold)
    print(f" {v['name']:12s} {Mloi/MD:6.3f}  {'oui' if sel else 'NON'} | {'oui' if not hold else 'NON'}  | {a:8.3f}   {b:8.3f}  | {cause} | {'oui' if not hold0 else 'NON'}")
print(f"  groupes selectionnes : {nsel} ; figes : {nfig}/{nsel}")

XC = 'donnees/donnees_astro/contenu/07_amas_groupes_xcop/xcop_eckert19.csv'
L = [l.strip() for l in open(XC) if l.strip() and not l.startswith('#')]; hd = L[0].split(',')
print("\n=== Amas X-COP (816, f_gas = 0,15), l_w = 100 pc ===")
print(" nom       c200  R200[kpc] M200[1e14] | fige | min p_c/g_D  min p_c/g_c* | cause | g_b/a0 en R200")
nx = nfx = 0
for l in L[1:]:
    v = dict(zip(hd, l.split(',')))
    c = float(v['c200']); R200 = float(v['R200_Mpc']) * 1e3; M200 = float(v['MHSE200']) * 1e14
    R = np.geomspace(10, R200, NPT)
    MN = M200 * mnfw(c * R / R200) / mnfw(c)
    Rm = R * KPC
    gb = G * 0.15 * MN * MSUN / Rm**2
    pc = G * 0.85 * MN * MSUN / Rm**2
    hold, a, b, cause = bilan(Rm, gb, pc)
    nx += 1; nfx += (not hold)
    print(f" {v['name']:9s} {c:5.2f} {R200:8.0f}  {M200/1e14:7.2f}    | {'oui' if not hold else 'NON'}  | {a:8.3f}   {b:8.3f}  | {cause} | {gb[-1]/A0:.4f}")
print(f"  amas figes : {nfx}/{nx}")
print(f"\nCRITERE D (14/14 et 12/12 figes) : {'SATISFAIT' if (nsel == 14 and nfig == 14 and nfx == 12 and nx == 12) else 'NON SATISFAIT'}")
