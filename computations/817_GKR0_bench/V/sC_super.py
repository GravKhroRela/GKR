"""817-V part C : 15 superspirals (Di Teodoro+23, table 3 ; 2nd extraction 812).
M_b = 10^logMs_dec + 10^logMgas (point mass) ; NFW halo (logMh = log M200, logc) up to 3 R200, then background (delta = 1) ;
R in [3 R_M ; 30 R200], l_w = 100 pc."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from base817 import *

CSV = 'computations/812_superspirals_bis/data/diteodoro23_ar5iv_2nd_extraction.csv'
L = [l.strip() for l in open(CSV) if l.strip() and not l.startswith('#')]
hd = L[0].split(',')
rows = [dict(zip(hd, l.split(','))) for l in L[1:]]
DOUTE = ('NGC5635', 'UGC12591')


def un(v, lw=100.0, delta=1.0, dlm=0.0, dlc=0.0, dmb=0.0):
    Mb = 10**(float(v['logMs_dec']) + dmb) + 10**float(v['logMgas'])
    M200 = 10**(float(v['logMh']) + dlm); c = 10**(float(v['logc']) + dlc)
    t = tenue(lambda R: G * Mb * MSUN / R**2, lambda R: Mc_halo(R, M200, c, delta), 3 * RM(Mb), 30 * R200_of(M200), lw)
    t.update(Mb=Mb, M200=M200, c=c, R200=R200_of(M200), RMk=RM(Mb) / KPC)
    return t


print("name       logMb  logM200  c    R_M(kpc) R200(kpc) eta | max margin R_opt(kpc) | min p_c/g_D min p_c/g_c* | holds  R1  R_eq (kpc) | cause")
n_ok = 0; n_ok13 = 0
for v in rows:
    t = un(v)
    eta = t['Mb'] / (FB * t['M200'])
    cause = '-' if t['covered'] else ('p_c > g_D everywhere' if t['n_gD'] == t['npt'] else ('f <= 0 (p_c <= g_D) everywhere' if t['n_gD'] == 0 else f"mixed ({t['n_gD']} pts p_c>g_D)"))
    n_ok += t['covered']; n_ok13 += t['covered'] and v['name'] not in DOUTE
    print(f"{v['name']:10s} {np.log10(t['Mb']):6.3f} {np.log10(t['M200']):6.2f} {t['c']:5.2f} {t['RMk']:7.2f} {t['R200']/KPC:8.1f} {eta:5.2f} | "
          f"{t['marge_max']:7.3f} {t['Ropt']/KPC:8.1f} | {t['pc_gD_min']:6.3f} {t['pc_gc_min']:6.3f} | "
          f"{'yes' if t['covered'] else 'NO'} {t['R1']/KPC if t['covered'] else 0:7.1f} {t['R_eq']/KPC:8.1f} | {cause}{'  [extremely uncertain decomposition]' if v['name'] in DOUTE else ''}")
print(f"\nTiennent : {n_ok}/15 ; without NGC5635 and UGC12591 : {n_ok13}/13")
print(f"CRITERION C (>= 13/15) : {'SATISFAIT' if n_ok >= 13 else 'NOT SATISFIED'}")

print("\n--- Information (outside the criterion) ---")
for lab, kw in [("l_w = 30 pc", dict(lw=30.0)), ("l_w -> 0", dict(lw=1e-6)), ("log M200 - 1 sigma", None), ("log M200 - 0,3 dex", dict(dlm=-0.3)),
                ("log c - 0,2 dex", dict(dlc=-0.2))]:
    n = 0
    for v in rows:
        k = kw if kw is not None else dict(dlm=-float(v['elogMh']))
        n += un(v, **k)['covered']
    print(f"  {lab:20s} : {n}/15 hold")
# analytic check : deep MOND, x = R/R_M, condition mu(x) < (2/3)x - tau x^3 ; mu_max = (4/9) x*, x* = sqrt(2/(9 tau))
print("\n--- Analytic check (deep MOND) : mu_max = (4/9)sqrt(2/(9 tau)), tau = 0.02531 l_w/R_M ; mu(R_opt) = M_c(<R)/M_b ---")
for v in rows:
    t = un(v)
    tau = 0.02531 * 0.1 / t['RMk']
    xs = np.sqrt(2 / (9 * tau)); Rs = xs * t['RMk'] * KPC
    mu = Mc_halo(np.array([Rs]), t['M200'], t['c'])[0] / (t['Mb'] * MSUN)
    print(f"  {v['name']:10s} x* = {xs:6.1f} (R* = {xs*t['RMk']:6.1f} kpc) ; mu_max = {4/9*xs:5.2f} ; mu_halo(R*) = {mu:6.2f} ; ratio = {mu/(4/9*xs):5.2f}")
