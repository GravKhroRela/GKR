"""817-V part D : 14 Gastaldello groups (model 813, mu = 0, selection M_law/M_D < 0.8 ; R in [10 kpc ; r_D])
and 12 X-COP clusters (model 816 : NFW, gas 0.15 M_NFW, condensate 0.85 M_NFW ; R in [10 kpc ; R200]) ; l_w = 100 pc.
GKR-0 criterion : f = [dP - g_b p_c]/4piG - 2 sigma_w/R > 0 with p_c <= g_D. Frozen = no point holds."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from base817 import *

NPT = 4000; LW = 100.0


def bilan(Rm, gb, pc, lw=LW):
    f, dP, gD = f_crit(Rm, gb, pc, lw)
    hold = (f > 0).any()
    ngd = int((pc > gD).sum()); nf = int(((pc <= gD) & ~(f > 0)).sum())
    cause = "-" if hold else ("p_c > g_D everywhere" if ngd == len(Rm) else f"mixed : p_c>g_D over {ngd}, f<=0 over {nf}")
    return hold, np.min(pc / gD), np.min(pc / (dP / gb)), cause


GA = 'data/web/gastaldello07_table4.csv'
L = [l.strip() for l in open(GA) if l.strip() and not l.startswith('#')]; hd = L[0].split(',')
print("=== Gastaldello groups (813, mu = 0), l_w = 100 pc ===")
print(" name         M_law/M_D sel | frozen | min p_c/g_D  min p_c/g_c* | cause | [l_w -> 0 : frozen ?]")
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
    print(f" {v['name']:12s} {Mloi/MD:6.3f}  {'yes' if sel else 'NO'} | {'yes' if not hold else 'NO'}  | {a:8.3f}   {b:8.3f}  | {cause} | {'yes' if not hold0 else 'NO'}")
print(f"  selected groups : {nsel} ; frozen : {nfig}/{nsel}")

XC = 'data/astro/content/07_clusters_groups_xcop/xcop_eckert19.csv'
L = [l.strip() for l in open(XC) if l.strip() and not l.startswith('#')]; hd = L[0].split(',')
print("\n=== X-COP clusters (816, f_gas = 0.15), l_w = 100 pc ===")
print(" name      c200  R200[kpc] M200[1e14] | frozen | min p_c/g_D  min p_c/g_c* | cause | g_b/a0 at R200")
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
    print(f" {v['name']:9s} {c:5.2f} {R200:8.0f}  {M200/1e14:7.2f}    | {'yes' if not hold else 'NO'}  | {a:8.3f}   {b:8.3f}  | {cause} | {gb[-1]/A0:.4f}")
print(f"  frozen clusters : {nfx}/{nx}")
print(f"\nCRITERION D (14/14 and 12/12 frozen) : {'SATISFAIT' if (nsel == 14 and nfig == 14 and nfx == 12 and nx == 12) else 'NOT SATISFIED'}")
