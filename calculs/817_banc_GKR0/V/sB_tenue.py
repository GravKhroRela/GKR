"""817-V partie B (2) : tenue des 175 galaxies SPARC.
Convention principale : Ud = 0,5, Ub = 0,7, halo NFW ajuste (tout le halo) jusqu'a 3 R200 puis fond delta = 1,
l_w = 100 pc, R in [R_last ; 30 R200]. g_b = G M_b,last / R^2 pour R >= R_last (egal a V_bar^2/R en R_last).
Variantes : V1 halo Moster (M* = 0,5 L[3.6], c = c_DM) ; V2 l_w = 30 pc ; V3 Ud = 0,6 (ajustement refait)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from base817 import *

HERE = os.path.dirname(os.path.abspath(__file__))


def run(F, halo='fit', lw=100.0, delta=1.0, npt=4000):
    res = []
    for i, name in enumerate(F['name']):
        Mbl = F['Mblast'][i]; Rl = F['Rlast'][i]
        if halo == 'fit':
            M200, c = 10**F['lm'][i], 10**F['lc'][i]
        else:
            M200 = moster_M200(0.5 * F['L36'][i]); c = 10**logc_DM(M200)
        gb_fun = lambda R, Mbl=Mbl: G * Mbl * MSUN / R**2
        Mc_fun = lambda R, M200=M200, c=c: Mc_halo(R, M200, c, delta)
        t = tenue(gb_fun, Mc_fun, Rl, 30 * R200_of(M200), lw, npt)
        t.update(name=name, Q=int(F['Q'][i]), M200=M200, c=c, R200=R200_of(M200), Rlast=Rl, Mbl=Mbl,
                 mu_last=Mc_halo(np.array([Rl]), M200, c, delta)[0] / (Mbl * MSUN))
        res.append(t)
    return res


def resume(res, titre):
    cov = np.array([r['couvert'] for r in res]); Q = np.array([r['Q'] for r in res])
    req = np.array([r['R_eq'] for r in res]) / KPC
    n1 = (Q == 1)
    print(f"\n### {titre}")
    print(f"  f_cov (175)   = {cov.sum()}/{len(cov)} = {cov.mean():.3f}")
    print(f"  f_cov (Q = 1) = {cov[n1].sum()}/{n1.sum()} = {cov[n1].mean():.3f}")
    for q in (2, 3):
        print(f"  f_cov (Q = {q}) = {cov[Q == q].sum()}/{(Q == q).sum()}")
    if cov.any():
        print(f"  R_eq (couvertes) : mediane = {np.median(req[cov]):.1f} kpc ; min = {req[cov].min():.1f} ; max = {req[cov].max():.1f} ; "
              f"R_eq/R200 mediane = {np.median([r['R_eq']/r['R200'] for r in res if r['couvert']]):.3f}")
    ngd = sum(1 for r in res if not r['couvert'] and r['n_gD'] == r['npt'])
    nf = sum(1 for r in res if not r['couvert'] and r['n_gD'] == 0)
    print(f"  echecs : p_c > g_D partout = {ngd} ; f <= 0 avec p_c <= g_D partout = {nf} ; mixtes = {(~cov).sum() - ngd - nf}")
    mm = np.array([r['marge_max'] for r in res])
    print(f"  marge max p_lim/p_c : mediane = {np.median(mm):.3f} ; quartiles = {np.percentile(mm, 25):.3f} / {np.percentile(mm, 75):.3f} ; max = {mm.max():.3f}")
    mu = np.array([r['mu_last'] for r in res])
    print(f"  mu(R_last) = M_c(<R_last)/M_b,last : mediane = {np.median(mu):.2f} ; quartiles {np.percentile(mu,25):.2f} / {np.percentile(mu,75):.2f}")
    return cov


if __name__ == '__main__':
    F5 = dict(np.load(os.path.join(HERE, 'fits_Ud0.5.npz')))
    F6 = dict(np.load(os.path.join(HERE, 'fits_Ud0.6.npz')))
    P = run(F5)
    covP = resume(P, "PRINCIPAL : Ud = 0,5, halo ajuste, l_w = 100 pc, delta = 1")
    print("\n  detail (principal) : nom Q | logM200 c | logMb,last | R_last R200 (kpc) | mu(R_last) | min p_c/g_D  min p_c/g_c* | marge max  R_opt/kpc | couvert R1 R_eq (kpc)")
    for r in P:
        print(f"  {r['name']:12s} {r['Q']} | {np.log10(r['M200']):6.3f} {r['c']:5.2f} | {np.log10(r['Mbl']):6.3f} | {r['Rlast']/KPC:6.1f} {r['R200']/KPC:6.1f} | "
              f"{r['mu_last']:6.2f} | {r['pc_gD_min']:6.3f} {r['pc_gc_min']:6.3f} | {r['marge_max']:6.3f} {r['Ropt']/KPC:8.1f} | "
              f"{'oui' if r['couvert'] else 'NON'} {r['R1']/KPC if r['couvert'] else 0:8.1f} {r['R_eq']/KPC:8.1f}{'>' if r['cap'] else ''}")
    V1 = run(F5, halo='moster'); resume(V1, "V1 : halo de Moster (M* = 0,5 L[3.6]), l_w = 100 pc")
    V2 = run(F5, lw=30.0); resume(V2, "V2 : l_w = 30 pc")
    V3 = run(F6); resume(V3, "V3 : Ud = 0,6 (ajustement refait)")
    # information : delta = 10, l_w -> 0
    I1 = run(F5, delta=10.0); resume(I1, "INFO : delta = 10")
    I2 = run(F5, lw=1e-6); resume(I2, "INFO : sans tension (l_w -> 0)")
    np.save(os.path.join(HERE, 'sB_res.npy'), dict(P=P, V1=V1, V2=V2, V3=V3, I1=I1, I2=I2), allow_pickle=True)
    ok = (np.mean(covP) >= 0.9) and (np.mean([r['couvert'] for r in P if r['Q'] == 1]) >= 0.9)
    print(f"\nCRITERE B (f_cov >= 0,9 sur 175 et sur Q = 1, principal) : {'SATISFAIT' if ok else 'NON SATISFAIT'}")
