import sys; sys.path.insert(0,'calculs/838_plateau_lentilles/V')
import v838 as V
from v838 import *
MOD = ['L','H1','H2','Lam']
KPC = 3.0857e19

def models_at(R, Mgal, H):
    out = {}
    for m in MOD:
        f = Mfun(m, Mgal, H)
        out[m] = DSigma(R, f, getattr(f,'Rw',None))
    return out

def report(tag, esd, C, ds1h, ds2u, b, sels):
    res = {}
    for bl, bb in [('principal b=ST', b), ('b=0', 0.0)]:
        for sl, sel in sels:
            n = len(esd) if sel is None else int(sel.sum())
            line = []
            for m in MOD:
                c = chi2(ds1h[m] + bb*ds2u, esd, C, sel); res[(bl,sl,m)] = c
                line.append(f"{m}: {c:8.2f} ({c/n:6.3f})")
            dH = res[(bl,sl,'H1')]-res[(bl,sl,'L')]; dH2 = res[(bl,sl,'H2')]-res[(bl,sl,'L')]
            print(f"  [{tag}] {bl:15s} {sl:10s} N={n:2d} | " + " | ".join(line) + f" | Δ_H={dH:+.2f} ; H2−L={dH2:+.2f}")
    return res

if __name__ == '__main__':
    rmode = sys.argv[1] if len(sys.argv)>1 else 'principal'
    if rmode == 'naif2h': V.DS2h_unit = V.DS2h_unit_naif
    if rmode.startswith('rmax'): V.RMAX = float(rmode[4:])*MPC
    print("mode:", rmode, "; RMAX = %.0f Mpc"%(V.RMAX/MPC))
    ALL = {}
    for stem, lab in [('Fig-4-C1_RAR-GAMA-isolated','D1'),('Fig-4-5-C1_RAR-KiDS-isolated','D2')]:
        x, esd, C = load_rar(stem)
        dlm_list = [0.0, -0.2, 0.2] if lab=='D1' else [0.0]
        for dlm in dlm_list:
            lm = 10.69 + dlm; Mg = 10**lm; H = halo(Mg); b, nu = b_ST(H.M200)
            R = np.sqrt(G*Mg*MS/x)
            print(f"\n{lab} log M_gal = {lm:.2f} : log M200 = {np.log10(H.M200):.4f}, c = {H.c:.3f}, R200 = {H.R200/KPC:.1f} kpc, nu = {nu:.4f}, b_ST = {b:.4f}")
            print("   R [kpc] :", " ".join(f"{r/KPC:.0f}" for r in R), "; R/R200 max = %.2f ; pts > R200 : %d ; > 2R200 : %d"%(R.max()/H.R200,(R>H.R200).sum(),(R>2*H.R200).sum()))
            ds = models_at(R, Mg, H); d2 = V.DS2h_unit(R)
            if dlm == 0.0:
                print("   ESD obs :", " ".join(f"{e:.2f}" for e in esd))
                for m in MOD: print(f"   {m:3s} 1h  :", " ".join(f"{e:.2f}" for e in ds[m]))
                print("   2h(b=1):", " ".join(f"{e:.3f}" for e in d2))
            sels = [('entier', None)]
            if lab=='D2': sels.append(('R≤0,3Mpc', x >= 7.56e-14))
            if lab=='D1': sels.append(('R≤0,3Mpc', R <= 0.3*MPC + 1))
            ALL[(lab,dlm)] = report(f"{lab} {lm:.2f}", esd, C, ds, d2*b, 1.0, sels) if False else report(f"{lab} {lm:.2f}", esd, C, ds, d2, b, sels)
    # D3
    R, esd, C, tr = load_fig3()
    ds = {m: np.empty(len(R)) for m in MOD}; d2b = np.empty(len(R))
    print()
    for k, lm in enumerate([9.4, 10.45, 10.7, 10.9]):
        s = tr==k; Ms = 10**lm; Mg = 1.3*Ms; H = halo(Mg); b, nu = b_ST(H.M200)
        Rk = R[s]*MPC
        print(f"D3 tranche {k+1} log M* = {lm} : log M200 = {np.log10(H.M200):.4f}, c = {H.c:.3f}, R200 = {H.R200/KPC:.1f} kpc, b_ST = {b:.4f} ; pts > R200 : {(Rk>H.R200).sum()}, > 2R200 : {(Rk>2*H.R200).sum()}")
        dd = models_at(Rk, Mg, H)
        for m in MOD: ds[m][s] = dd[m]
        d2b[s] = b*V.DS2h_unit(Rk)
    # report with b per tranche: pass d2b and b=1
    res = {}
    for bl, bb in [('principal b=ST', 1.0), ('b=0', 0.0)]:
        for sl, sel in [('entier', None), ('R≤0,3Mpc', R<=0.3)]:
            n = len(esd) if sel is None else int(sel.sum()); line=[]
            for m in MOD:
                c = chi2(ds[m]+bb*d2b, esd, C, sel); res[(bl,sl,m)]=c; line.append(f"{m}: {c:8.2f} ({c/n:6.3f})")
            print(f"  [D3] {bl:15s} {sl:10s} N={n:2d} | " + " | ".join(line) + f" | Δ_H={res[(bl,sl,'H1')]-res[(bl,sl,'L')]:+.2f} ; H2−L={res[(bl,sl,'H2')]-res[(bl,sl,'L')]:+.2f}")
    # par tranche (principal)
    for k in range(4):
        s = tr==k
        print(f"   tranche {k+1} (principal) : " + " ; ".join(f"{m} {chi2(ds[m]+d2b, esd, C, s):.2f}" for m in MOD))
