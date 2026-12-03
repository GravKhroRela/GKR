# Dossier 850b -- E. Forme F2 (ressort dans la phase figee + cout eps_b = W0p) contre KiDS et la croissance. python3 -I -B e_850b.py > e_850b_sortie.txt
import io, contextlib, numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad, solve_ivp
src = open('calculs/839_splashback/E/e_839.py').read().split("Mg = 10 ** 10.69")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
A0v = 1.132e-10; Bv = 6 * A0v; Apol = Bv ** 2 / (2 * np.pi * G); Ups = 5.96e5; kap = 10.0
W0p = 1.6565e-3 / (16 * np.pi) * Apol; fc = 1 - OMB / OMM
Dy2 = lambda y: y * (np.sqrt(1 + 9 * y * y) - 3 * y)
G2L = lambda y: y ** 3 - ((1 + 9 * y * y) ** 1.5 - 1) / 27
gl = lambda gN: np.sqrt(gN * A0v) if gN < 1e-6 * A0v else (gN + A0v if gN > 1e3 * A0v else glaw(gN))
def y_of_g(g): return brentq(lambda y: Bv * (2 * y - Dy2(y)) - g, 0, 1e9)
def bord_F2(M200, Mb, eb=W0p, z=0.0):
    R2 = R200of(M200); c = cDM(M200); rs = R2 / c; rhos = M200 / (4 * np.pi * rs ** 3 * mf(c))
    rho = lambda r: rhos / ((r / rs) * (1 + r / rs) ** 2); Mr = lambda r: M200 * mf(r / rs) / mf(c)
    Rs = Rsp(M200, z, 1.5)
    def D(r):
        vol = Apol * abs(G2L(y_of_g(gl(G * Mb / r ** 2))))
        Ems = kap / 2 * fc * rho(r) * 3 * quad(lambda x: rho(x) * G * Mr(x) / x ** 2, r, 200 * R2, limit=200)[0] / rho(r) if r < Rs else 0.0
        return vol + Ems - eb - 2 * Ups / r
    rr = np.geomspace(0.01 * R2, 20 * R2, 300); v = [D(r) for r in rr]
    i = next((k for k, x in enumerate(v) if x <= 0), len(rr) - 1)
    return rr[i], Rs, R2
def modE(Mgal, Rs_, b, eb):
    M200 = moster(Mgal / 1.3); Re, Rsp_, R2 = bord_F2(M200, Mgal, eb, ZL)
    Mph = lambda r: glaw(G * Mgal / r ** 2) * r ** 2 / G; Me = Mph(Re)
    f = lambda r: Mph(r) if r <= Re else Me + MNFW(r, M200) - MNFW(Re, M200)
    return 4 * G * (DSigma(f, Rs_) + DS2h(Rs_, b)), Re, Rsp_, R2
# --- D3 (copie de 839)

bins = [8.5, 10.3, 10.6, 10.8]; mids = [9.4, 10.45, 10.7, 10.9]
ys = []; Rss = []; idx = {}; off = 0
for k in range(4):
    a = np.loadtxt(f'{K}/Fig-3_Lensing-rotation-curves_Massbin-{k+1}.txt')
    Rss.append(a[:, 0] * MPC); ys.append(a[:, 1] / a[:, 4] * CONV); idx[bins[k]] = (off, a[:, 0]); off += len(a)
N = off; C3 = np.zeros((N, N))
for l in open(f'{K}/Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt'):
    if l.startswith('#') or not l.strip(): continue
    v = list(map(float, l.split()[:7])); oi, ri = idx[v[0]]; oj, rj = idx[v[1]]
    C3[oi + int(np.argmin(abs(ri - v[2]))), oj + int(np.argmin(abs(rj - v[3])))] = v[4] / v[6] * CONV ** 2
y3 = np.concatenate(ys); R3 = np.concatenate(Rss)
print('Bords F2 (eps_b = W0p) pour les tranches KiDS :')
for m in mids:
    Mgal = 1.3 * 10 ** m * MS; M200 = moster(Mgal / 1.3); Re, Rs_, R2 = bord_F2(M200, Mgal, W0p, ZL)
    print(f'  log M* = {m} : M200 = 10^{np.log10(M200/MS):.2f} ; R200 = {R2/MPC*1e3:.0f} kpc ; R_sp = {Rs_/MPC*1e3:.0f} kpc ; bord F2 = {Re/MPC*1e3:.0f} kpc')
print('\nKiDS D3 (4 tranches), biais ST : chi2 de la loi partout (L), bord R_sp (S), bord F2 (E)')
for eb, lab in ((W0p, 'W0p'), (W0p / 3, 'W0p/3')):
    PL, PS, PE = [], [], []
    for k in range(4):
        Mgal = 1.3 * 10 ** mids[k] * MS; b = biaisST(moster(Mgal / 1.3))
        P = modS(Mgal, Rss[k], b, 1.5); PL.append(P['L']); PS.append(P['S'])
        PE.append(modE(Mgal, Rss[k], b, eb)[0])
    PL, PS, PE = map(np.concatenate, (PL, PS, PE))
    for fs in (1.0, 1.3):
        boost = np.where(R3 > 0.3 * MPC, fs, 1.0)
        cL, cS, cE = (chi(y3, C3, P_ * boost, np.arange(N)) for P_ in (PL, PS, PE))
        print(f'  eps_b = {lab:6s} f_sat = {fs} : L = {cL:6.1f} ; S = {cS:6.1f} ; E = {cE:6.1f} ; E - L = {cE-cL:+6.1f} ; E - S = {cE-cS:+6.1f}')
    sel = R3 <= 0.3 * MPC
    cL, cE = chi(y3[sel], C3[np.ix_(sel, sel)], PL[sel], np.arange(sel.sum())), chi(y3[sel], C3[np.ix_(sel, sel)], PE[sel], np.arange(sel.sum()))
    print(f'  eps_b = {lab:6s} R <= 0,3 Mpc seulement : L = {cL:6.1f} ; E = {cE:6.1f} ; E - L = {cE-cL:+6.1f}')
