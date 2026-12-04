"""V-845 part A : tolerance of growth to the retained baryon fraction f_ret. Written by V, no E/ read.
Reuses V/842 (v842.py : eps, ebar, grow, Mc_of, fgas, Mdeg), itself built on V/839 and V/841.
Model (protocol 845) : M_b = max(1.3 M_*, f_ret f_b M200) if M200 >= M_c(z), M_b = 1.3 M_* otherwise."""
import sys
sys.path.insert(0, 'computations/842_baryons_small_halos/V')
import numpy as np
from scipy.optimize import brentq
import v842 as V

out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

PAR = dict(fr=0.1, kind='const', slope=0.3, Mcfac=1.0, smooth=False)
_old = V.Mb_of

def fret_of(M200):
    if PAR['kind'] == 'const': return PAR['fr']
    return min(1.0, PAR['fr'] * (M200 / 1e12)**PAR['slope'])

def Mb_845(M200, z, model, halo_z=False):
    if model != 'ret': return _old(M200, z, model, halo_z)
    Ms13 = 1.3 * V.Mstar(M200, z, halo_z)
    if PAR['smooth']:   # reading outside the protocol : Gnedin cut instead of the step
        return max(Ms13, fret_of(M200) * V.FB * M200 * V.fgas(M200, z, PAR['Mcfac']))
    if M200 >= V.Mc_of(z, PAR['Mcfac']):
        return max(Ms13, fret_of(M200) * V.FB * M200)
    return Ms13
V.Mb_of = Mb_845

ZG = [0, 0.5, 1, 2, 3, 5, 6, 8, 10]
def run(fr, **kw):
    PAR.update(dict(fr=fr, kind='const', slope=0.3, Mcfac=1.0, smooth=False)); PAR.update(kw)
    eb = np.array([V.ebar(z, 'ret')[0] for z in ZG])
    return V.grow(ZG, eb), eb

def fmt(o):
    return (f"s8r = {o['s8r']:.4f} ({o['s8r']-1:+.3f}) ; fs8(0,3) = {o[0.3]:.4f} ({o[0.3]-1:+.3f}) ; "
            f"fs8(0,5) = {o[0.5]:.4f} ({o[0.5]-1:+.3f}) ; C1 {'T' if V.C1(o) else 'V'} C2 {'T' if V.C2(o) else 'V'}")

# bounds : for each quantity q, we look for q = 1 +/- 0.1 as a function of f_ret
def bornes(kw, lo=1e-3, hi=1.0):
    res = {}
    for q in ('s8r', 0.3, 0.5):
        for tgt in (0.9, 1.1):
            g = lambda f: run(f, **kw)[0][q] - tgt
            a, b = g(lo), g(hi)
            res[(q, tgt)] = brentq(g, lo, hi, xtol=2e-4) if a * b < 0 else None
    return res

if __name__ == '__main__':
    P(f"f_b = {V.FB:.5f} ; M_c(0) = {V.Mc_of(0):.3e} Msun ; M_c(6) = {V.Mc_of(6):.3e} ; z > 6 : {V.Mc_of(7):.0e}")
    # checks
    PAR.update(fr=0.0); P(f"check : f_ret=0 -> eps(1e10, 0) = {V.eps(1e10, 0, 'ret')[0]:+.4f} (V/842 (a) : -0,561)")
    o, eb = run(0.0); P("check f_ret = 0 (= model (a) of 842 : 0.9258 / 0.8759 / 0.8770) : " + fmt(o))
    o, eb = run(1.0); P("check f_ret = 1 (close to (c) of 842, except below M_c : 1.540) : " + fmt(o))

    FR = [round(x, 2) for x in np.arange(0.05, 0.3001, 0.05)] + [round(x, 1) for x in np.arange(0.4, 1.0001, 0.1)]
    P("\nMass : log M_c(z) = " + " ".join(f"{np.log10(V.Mc_of(z)):.2f}" for z in ZG))
    P("\nf_ret(M) of the variant = f12 (M/1e12)^0.3 capped at 1 : f/f12 at 1e8, 1e9, 1e10, 1e11, 1e12, 1e13 = "
      + " ".join(f"{(10**l/1e12)**0.3:.4f}" for l in (8, 9, 10, 11, 12, 13)))

    LECT = [('A : constant f_ret', dict(kind='const')),
            ('A : f_ret(M) = f12 (M/1e12)^0,3', dict(kind='mass')),
            ('[outside] constant, M_c x 0.5', dict(kind='const', Mcfac=0.5)),
            ('[outside] constant, M_c x 2', dict(kind='const', Mcfac=2.0)),
            ('[outside] constant, Gnedin cut', dict(kind='const', smooth=True)),
            ('[outside] mass, M_c x 0.5', dict(kind='mass', Mcfac=0.5)),
            ('[outside] mass, M_c x 2', dict(kind='mass', Mcfac=2.0)),
            ('[outside] mass, Gnedin cut', dict(kind='mass', smooth=True))]
    TAB = {}
    for lab, kw in LECT:
        P(f"\n=== {lab} ===")
        rows = []
        for f in FR:
            o, eb = run(f, **kw)
            rows.append((f, o, eb))
            P(f"  f={f:4.2f} : " + fmt(o) + " | ebar z=0,0.5,1,2 : " + " ".join(f"{x:+.3f}" for x in eb[:4]))
        TAB[lab] = rows
        adm = [f for f, o, _ in rows if V.ok(o)]
        P(f"  admissible on the grid : {adm if adm else 'none'}")
        b = bornes(kw)
        P("  bounds (roots of q = 0.9 / 1.1 in f_ret within [1e-3, 1]) : "
          + " ; ".join(f"{'s8' if q=='s8r' else 'fs8('+str(q)+')'}={t}: " + (f"{v:.4f}" if v else '-') for (q, t), v in b.items()))
        # exact window : intersection of the intervals where each quantity is in [0.9 ; 1.1]
        # (the quantities increase with f_ret : checked on the grid)
        lo = max([v for (q, t), v in b.items() if t == 0.9 and v] + [0.0])
        his = [v for (q, t), v in b.items() if t == 1.1 and v]
        hi = min(his) if his else 1.0
        P(f"  WINDOW : f_ret in [{lo:.4f} ; {hi:.4f}]" + ("  (vide)" if lo >= hi else ""))
    # monotonicity
    for lab in TAB:
        r = TAB[lab]
        mono = all(r[i+1][1][q] >= r[i][1][q] for i in range(len(r)-1) for q in ('s8r', 0.3, 0.5))
        P(f"increasing monotonicity in f_ret ({lab}) : {mono}")
    # information : eps(M, z=0) for a few f_ret
    P("\neps(M, z=0), constant f_ret :")
    for f in (0.05, 0.1, 0.2, 0.5, 1.0):
        PAR.update(fr=f, kind='const', Mcfac=1.0, smooth=False)
        P(f"  f={f}: " + "  ".join(f"logM={l}: {V.eps(10**l, 0, 'ret')[0]:+.3f}" for l in (8, 9, 10, 10.5, 11, 12, 12.5)))
    open('computations/845_baryon_budget/V/run_principal.out', 'w').write('\n'.join(out) + '\n')
