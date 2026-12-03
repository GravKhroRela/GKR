# Dossier 850e -- E. F2 avec selection exacte : bords, KiDS, croissance. python3 -I -B e_850e.py > e_850e_sortie.txt
import io, contextlib, numpy as np
src = open('calculs/850_confinement/E/e_850b.py').read().split("print('Bords F2")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
exec(open('bord_exact.py').read())
def modX(Mgal, Rs_, b):
    M200 = moster(Mgal / 1.3); Re, Rsp_, R2 = bord_exact(M200, Mgal, None, ZL)
    Mph = lambda r: glaw(G * Mgal / r ** 2) * r ** 2 / G; Me = Mph(Re)
    f = lambda r: Mph(r) if r <= Re else Me + MNFW(r, M200) - MNFW(Re, M200)
    return 4 * G * (DSigma(f, Rs_) + DS2h(Rs_, b)), Re, Rsp_, R2
print('Bords F2 avec selection exacte (tranches KiDS) :')
PL, PX = [], []
for k in range(4):
    Mgal = 1.3 * 10 ** mids[k] * MS; M200 = moster(Mgal / 1.3); b = biaisST(M200)
    P = modS(Mgal, Rss[k], b, 1.5); PL.append(P['L'])
    pX, Re, Rs_, R2 = modX(Mgal, Rss[k], b); PX.append(pX)
    print(f'  log M* = {mids[k]} : R200 = {R2/MPC*1e3:.0f} kpc ; R_sp = {Rs_/MPC*1e3:.0f} kpc ; bord = {Re/MPC*1e3:.0f} kpc')
PL, PX = np.concatenate(PL), np.concatenate(PX); sel = R3 <= 0.3 * MPC
cL = chi(y3[sel], C3[np.ix_(sel, sel)], PL[sel], np.arange(sel.sum())); cX = chi(y3[sel], C3[np.ix_(sel, sel)], PX[sel], np.arange(sel.sum()))
print(f'KiDS R <= 0,3 Mpc : loi partout {cL:.1f} ; F2 selection exacte {cX:.1f} ; difference {cX-cL:+.1f}')
for fs in (1.0, 1.3):
    boost = np.where(R3 > 0.3 * MPC, fs, 1.0)
    print(f'KiDS tous rayons f_sat = {fs} : loi {chi(y3, C3, PL*boost, np.arange(N)):.1f} ; F2-sel {chi(y3, C3, PX*boost, np.arange(N)):.1f}')
