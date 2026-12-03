# Dossier 839 -- E. python3 -I -B e_839.py > e_839_sortie.txt
import io, contextlib, glob, os, numpy as np
from scipy.optimize import brentq
src = open('calculs/838_plateau_lentilles/E/e_838.py').read().split('res = {}')[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
def Rsp(M200, z, Gam):
    rhom = OMM * RHOC * (1 + z) ** 3
    R200m = brentq(lambda r: MNFW(r, M200) - 4 / 3 * np.pi * 200 * rhom * r ** 3, 0.3 * R200of(M200), 10 * R200of(M200))
    Omz = OMM * (1 + z) ** 3 / (OMM * (1 + z) ** 3 + OML)
    return 0.54 * (1 + 0.53 * Omz) * (1 + 1.36 * np.exp(-Gam / 3.04)) * R200m
def modS(Mgal, Rs, b, Gam):
    M200 = moster(Mgal / 1.3); Rw = Rsp(M200, ZL, Gam)
    Mph = lambda r: glaw(G * Mgal / r ** 2) * r ** 2 / G; Mw = Mph(Rw)
    MD = {'L': Mph, 'S': lambda r: Mph(r) if r <= Rw else Mw + MNFW(r, M200) - MNFW(Rw, M200)}
    d2 = DS2h(Rs, b)
    return {k: 4 * G * (DSigma(f, Rs) + d2) for k, f in MD.items()}
Mg = 10 ** 10.69 * MS; M2 = moster(Mg / 1.3)
for Gm in (0.5, 1.5, 3):
    print(f'R_sp/R200c (galaxie KiDS moyenne, Gamma={Gm}) = {Rsp(M2, ZL, Gm)/R200of(M2):.2f}')
# --- D3 : KiDS en tranches (rayons)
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
print('\nPartie A')
gbG, yG, CG = lire_rar('Fig-4-C1_RAR-GAMA-isolated'); gbK, yK, CK = lire_rar('Fig-4-5-C1_RAR-KiDS-isolated')
for Gm in (1.5, 0.5, 3):
    for bflag in (True, False):
        out = []
        for lab, gb, y, C in (('D1', gbG, yG, CG), ('D2', gbK, yK, CK)):
            Rs = np.sqrt(G * Mg / gb); b = biaisST(M2) if bflag else 0.0
            P = modS(Mg, Rs, b, Gm)
            for fs in (1.0, 1.3):
                boost = np.where(Rs > 0.3 * MPC, fs, 1.0)
                cL = chi(y, C, P['L'] * boost, np.arange(len(gb))); cS = chi(y, C, P['S'] * boost, np.arange(len(gb)))
                out.append(f'{lab} f_sat={fs}: L={cL:6.1f} S={cS:6.1f} d={cS-cL:+6.1f}')
        # D3
        PL, PS = [], []
        for k in range(4):
            Mgal = 1.3 * 10 ** mids[k] * MS; b = biaisST(moster(Mgal / 1.3)) if bflag else 0.0
            P = modS(Mgal, Rss[k], b, Gm); PL.append(P['L']); PS.append(P['S'])
        PL, PS = np.concatenate(PL), np.concatenate(PS)
        for fs in (1.0, 1.3):
            boost = np.where(R3 > 0.3 * MPC, fs, 1.0)
            cL = chi(y3, C3, PL * boost, np.arange(N)); cS = chi(y3, C3, PS * boost, np.arange(N))
            out.append(f'D3 f_sat={fs}: L={cL:6.1f} S={cS:6.1f} d={cS-cL:+6.1f}')
        print(f' Gamma={Gm} b={"ST" if bflag else "0 "} | ' + ' | '.join(out))
# --- Partie B
print('\nPartie B : eps(M) = M_ph(R_sp)/M_LCDM(R_sp) - 1 (Gamma = 1,5)')
def mstar_of(M200, z=0):  # Moster z=0
    return M200 * 2 * 0.0351 / ((M200 / 10 ** 11.590 / MS) ** -1.376 + (M200 / 10 ** 11.590 / MS) ** 0.608)
lM = np.arange(10.5, 13.01, 0.25)
def nST(M, z):
    Rh = (3 * M / (4 * np.pi * OMM * RHOC)) ** (1 / 3) / MPC * h
    Dz = Dgr(z) if z > 0 else 1.0
    s = np.sqrt(AMP) * sig0(Rh) * Dz; s2 = np.sqrt(AMP) * sig0(Rh * 1.01) * Dz
    dls = (np.log(s2) - np.log(s)) / np.log(1.01 ** 3); nu = 1.686 / s; a_, p_, A_ = 0.707, 0.3, 0.3222
    return OMM * RHOC / M * A_ * np.sqrt(2 * a_ / np.pi) * (1 + (a_ * nu ** 2) ** -p_) * nu * np.exp(-a_ * nu ** 2 / 2) * abs(dls)
EB = {}
for z in (0.0, 0.25, 0.5, 1.0, 2.0):
    eps, w = [], []
    for l in lM:
        M200 = 10 ** l * MS; Mb = 1.3 * mstar_of(M200); R = Rsp(M200, z, 1.5)
        Mph = glaw(G * Mb / R ** 2) * R ** 2 / G; ML = Mb + MNFW(R, M200)
        e = Mph / ML - 1; eps.append(e); w.append(nST(M200, z) * M200 * MNFW(R, M200) / M200)
        if z == 0: print(f'  log M200 = {l:5.2f} : M_b = {Mb/MS:.2e}, R_sp = {R/KPC:5.0f} kpc ({R/R200of(M200):.2f} R200c), eps = {e:+.3f}')
    eps, w = np.array(eps), np.array(w)
    ebar = np.trapezoid(w * eps, lM * np.log(10)) / (OMM * RHOC)
    fr = np.trapezoid(w, lM * np.log(10)) / (OMM * RHOC)
    EB[z] = ebar
    print(f'  z = {z} : fraction de masse dans les R_sp de ces halos = {fr:.3f} ; eps_barre = {ebar:+.4f}')
# --- croissance avec mu = 1 + eps_barre(z) (erratum declare : critere de 837 recalibre)
from scipy.integrate import solve_ivp
zs = np.array(sorted(EB)); es = np.array([EB[z] for z in zs])
def croiss(mu):
    def f(la, y):
        a = np.exp(la); E2 = OMM * a ** -3 + OML; Om = OMM * a ** -3 / E2
        return [y[1], -(2 - 1.5 * Om) * y[1] + 1.5 * Om * mu(1 / a - 1) * y[0]]
    return solve_ivp(f, [np.log(1e-3), 0], [1e-3, 1e-3], dense_output=True, rtol=1e-9, atol=1e-14, max_step=0.01)
s0 = croiss(lambda z: 1.0); s1 = croiss(lambda z: 1 + float(np.interp(z, zs, es)) if z <= 2 else 1.0)
print(f'  croissance : sigma8(0)/LCDM = {s1.sol(0)[0]/s0.sol(0)[0]:.4f} ; fsigma8/LCDM z=0,3 : {s1.sol(np.log(1/1.3))[1]/s0.sol(np.log(1/1.3))[1]:.4f} ; z=0,5 : {s1.sol(np.log(1/1.5))[1]/s0.sol(np.log(1/1.5))[1]:.4f}')
# --- Partie C
U = 'donnees'
Lmap = {}
for line in open(f'{U}/sparc/SPARC_Lelli2016c.mrt', encoding='latin-1'):
    f = line.split()
    if len(f) >= 18 and f[1].isdigit() and f[17].isdigit(): Lmap[f[0]] = float(f[7]) * 1e9
tot = ins = 0
for fn in glob.glob(f'{U}/sparc/rotmod/*_rotmod.dat'):
    nom = os.path.basename(fn).replace('_rotmod.dat', ''); R = np.loadtxt(fn)[:, 0] * KPC
    M200 = moster(0.5 * Lmap[nom] * MS); Rw = Rsp(M200, 0.0, 1.5)
    tot += len(R); ins += int((R < Rw).sum())
print(f'\nPartie C : points SPARC dans R_sp = {ins}/{tot} = {ins/tot:.4f}')
