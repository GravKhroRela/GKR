"""V-845 partie A : tolerance de la croissance a la fraction baryonique retenue f_ret. Ecrit par V, aucun E/ lu.
Reutilise V/842 (v842.py : eps, ebar, grow, Mc_of, fgas, Mdeg), lui-meme bati sur V/839 et V/841.
Modele (protocole 845) : M_b = max(1,3 M_*, f_ret f_b M200) si M200 >= M_c(z), M_b = 1,3 M_* sinon."""
import sys
sys.path.insert(0, 'calculs/842_baryons_petits_halos/V')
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
    if PAR['smooth']:   # lecture hors protocole : coupure de Gnedin au lieu de la marche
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

# bornes : chaque quantite q, on cherche q = 1 +/- 0,1 en fonction de f_ret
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
    # controles
    PAR.update(fr=0.0); P(f"controle : f_ret=0 -> eps(1e10, 0) = {V.eps(1e10, 0, 'ret')[0]:+.4f} (V/842 (a) : -0,561)")
    o, eb = run(0.0); P("controle f_ret = 0 (= modele (a) de 842 : 0,9258 / 0,8759 / 0,8770) : " + fmt(o))
    o, eb = run(1.0); P("controle f_ret = 1 (proche de (c) de 842, sauf sous M_c : 1,540) : " + fmt(o))

    FR = [round(x, 2) for x in np.arange(0.05, 0.3001, 0.05)] + [round(x, 1) for x in np.arange(0.4, 1.0001, 0.1)]
    P("\nMasse : log M_c(z) = " + " ".join(f"{np.log10(V.Mc_of(z)):.2f}" for z in ZG))
    P("\nf_ret(M) de la variante = f12 (M/1e12)^0,3 plafonne a 1 : f/f12 a 1e8, 1e9, 1e10, 1e11, 1e12, 1e13 = "
      + " ".join(f"{(10**l/1e12)**0.3:.4f}" for l in (8, 9, 10, 11, 12, 13)))

    LECT = [('A : f_ret constant', dict(kind='const')),
            ('A : f_ret(M) = f12 (M/1e12)^0,3', dict(kind='mass')),
            ('[hors] constant, M_c x 0,5', dict(kind='const', Mcfac=0.5)),
            ('[hors] constant, M_c x 2', dict(kind='const', Mcfac=2.0)),
            ('[hors] constant, coupure Gnedin', dict(kind='const', smooth=True)),
            ('[hors] masse, M_c x 0,5', dict(kind='mass', Mcfac=0.5)),
            ('[hors] masse, M_c x 2', dict(kind='mass', Mcfac=2.0)),
            ('[hors] masse, coupure Gnedin', dict(kind='mass', smooth=True))]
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
        P(f"  admissibles sur la grille : {adm if adm else 'aucun'}")
        b = bornes(kw)
        P("  bornes (racines de q = 0,9 / 1,1 en f_ret dans [1e-3, 1]) : "
          + " ; ".join(f"{'s8' if q=='s8r' else 'fs8('+str(q)+')'}={t}: " + (f"{v:.4f}" if v else '-') for (q, t), v in b.items()))
        # fenetre exacte : intersection des intervalles ou chaque quantite est dans [0,9 ; 1,1]
        # (les quantites croissent avec f_ret : verifie sur la grille)
        lo = max([v for (q, t), v in b.items() if t == 0.9 and v] + [0.0])
        his = [v for (q, t), v in b.items() if t == 1.1 and v]
        hi = min(his) if his else 1.0
        P(f"  FENETRE : f_ret in [{lo:.4f} ; {hi:.4f}]" + ("  (vide)" if lo >= hi else ""))
    # monotonie
    for lab in TAB:
        r = TAB[lab]
        mono = all(r[i+1][1][q] >= r[i][1][q] for i in range(len(r)-1) for q in ('s8r', 0.3, 0.5))
        P(f"monotonie croissante en f_ret ({lab}) : {mono}")
    # information : eps(M, z=0) pour quelques f_ret
    P("\neps(M, z=0), f_ret constant :")
    for f in (0.05, 0.1, 0.2, 0.5, 1.0):
        PAR.update(fr=f, kind='const', Mcfac=1.0, smooth=False)
        P(f"  f={f}: " + "  ".join(f"logM={l}: {V.eps(10**l, 0, 'ret')[0]:+.3f}" for l in (8, 9, 10, 10.5, 11, 12, 12.5)))
    open('calculs/845_budget_baryons/V/run_principal.out', 'w').write('\n'.join(out) + '\n')
