# Dossier 838 -- E. python3 -I -B e_838.py > e_838_sortie.txt
import numpy as np
from scipy.optimize import brentq
G = 6.674e-11; MS = 1.989e30; PC = 3.0857e16; KPC = 1e3 * PC; MPC = 1e6 * PC
H0 = 67.4; h = 0.674; OMM, OMB, OML = 0.315, 0.049, 0.685; NS, S8 = 0.965, 0.811
A0 = 1.132e-10; B = 6 * A0
RHOC = 3 * (H0 * 1e3 / MPC) ** 2 / (8 * np.pi * G); ZL = 0.22
K = 'donnees/donnees_astro/contenu/06_lentilles_brouwer_mistele/brouwer'
CONV = MS / PC ** 2 * 4 * G
# --- loi
Dy = lambda y: y * (np.sqrt(1 + 9 * y * y) - 3 * y)
def glaw(gN): y = brentq(lambda t: 2 * B * (t - Dy(t)) - gN, 0, 1e9, xtol=1e-300, rtol=1e-12); return B * (2 * y - Dy(y))
# --- halos
def moster(Ms):
    f = lambda l: np.log10(2 * 0.0351 / ((10 ** (l - 11.590)) ** -1.376 + (10 ** (l - 11.590)) ** 0.608) * 10 ** l) - np.log10(Ms / MS)
    return 10 ** brentq(f, 8, 16) * MS
cDM = lambda M: 10 ** (0.905 - 0.101 * np.log10(M / MS * h / 1e12))
R200of = lambda M: (3 * M / (4 * np.pi * 200 * RHOC)) ** (1 / 3)
mf = lambda x: np.log(1 + x) - x / (1 + x)
def MNFW(r, M200):
    c = cDM(M200); rs = R200of(M200) / c; return M200 * mf(r / rs) / mf(c)
# --- spectre, sigma, xi
GAM = OMM * h * np.exp(-OMB * (1 + np.sqrt(2 * h) / OMM))
def T(k): q = k / GAM; return np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -0.25
lk = np.linspace(-5, 2.5, 200000); kk = 10 ** lk; Pk0 = kk ** NS * T(kk) ** 2
def sig0(Rh): x = kk * Rh; W = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3; return np.sqrt(np.trapezoid(Pk0 * W ** 2 * kk ** 3 / (2 * np.pi ** 2), lk * np.log(10)))
AMP = (S8 / sig0(8.0)) ** 2
def Dgr(z):
    a_ = 1 / (1 + z); E = lambda a: np.sqrt(OMM * a ** -3 + OML)
    I = lambda a: np.trapezoid(1 / (np.linspace(1e-4, a, 4000) * E(np.linspace(1e-4, a, 4000))) ** 3, np.linspace(1e-4, a, 4000))
    return E(a_) * I(a_) / (E(1) * I(1))
DZ = Dgr(ZL)
def xi(rh):  # r en Mpc/h comobile
    out = []
    for r in np.atleast_1d(rh):
        x = kk * r; out.append(AMP * DZ ** 2 * np.trapezoid(Pk0 * kk ** 3 / (2 * np.pi ** 2) * np.sin(x) / x * np.exp(-(kk / 50) ** 2), lk * np.log(10)))
    return np.array(out)
rg = np.geomspace(1e-3, 300, 400); xig = xi(rg)
xif = lambda r: np.interp(np.log(r), np.log(rg), xig)
def wproj(Rh):
    p = np.geomspace(1e-4, 100 * h, 600); return 2 * np.trapezoid(xif(np.sqrt(Rh ** 2 + p ** 2)), p)
Rgh = np.geomspace(1e-3, 30, 300); wg = np.array([wproj(r) for r in Rgh])
def DS2h(Rphys, b):  # kg/m^2, R physique en m
    Rh = Rphys * (1 + ZL) / MPC * h
    wbar = np.array([2 / R ** 2 * np.trapezoid(np.interp(np.log(np.geomspace(1e-3, R, 300)), np.log(Rgh), wg) * np.geomspace(1e-3, R, 300) ** 2, np.log(np.geomspace(1e-3, R, 300))) for R in np.atleast_1d(Rh)])
    w = np.interp(np.log(Rh), np.log(Rgh), wg)
    return b * OMM * RHOC * (1 + ZL) ** 2 * (wbar - w) * MPC / h
def biaisST(M):
    Rh = (3 * M / (4 * np.pi * OMM * RHOC)) ** (1 / 3) / MPC * h
    nu = 1.686 / (np.sqrt(AMP) * sig0(Rh) * DZ); a_, p_ = 0.707, 0.3
    return 1 + (a_ * nu ** 2 - 1) / 1.686 + 2 * p_ / (1.686 * (1 + (a_ * nu ** 2) ** p_))
# --- projection d'un profil M(r)
rr = np.geomspace(1 * KPC, 20 * MPC, 3000)
def DSigma(Mfun, Rs):
    Mr = np.array([Mfun(r) for r in rr]); dM = np.gradient(Mr, rr)
    out = []
    for R in Rs:
        t = np.linspace(0, np.arccosh(rr[-1] / R), 2000)[1:]; r = R * np.cosh(t)
        Sig = np.trapezoid(np.interp(r, rr, dM) / (2 * np.pi * r), t)
        f = np.where(rr <= R, 1.0, 1 - np.sqrt(np.clip(1 - (R / rr) ** 2, 0, 1)))
        Mcyl = Mr[0] + np.trapezoid(dM * f, rr)
        out.append(Mcyl / (np.pi * R * R) - Sig)
    return np.array(out)
def modeles(Mgal, Rs, b):
    M200 = moster(Mgal / 1.3); R2 = R200of(M200)
    Mph = lambda r: glaw(G * Mgal / r ** 2) * r ** 2 / G
    def H(Rw):
        Mw = Mph(Rw); return lambda r: Mph(r) if r <= Rw else Mw + MNFW(r, M200) - MNFW(Rw, M200)
    MD = {'L': Mph, 'H1': H(R2), 'H2': H(2 * R2), 'Lam': lambda r: Mgal + MNFW(r, M200)}
    d2 = DS2h(Rs, b)
    return {k: 4 * G * (DSigma(f, Rs) + d2) for k, f in MD.items()}, M200
# --- donnees RAR (D1, D2)
def lire_rar(nom):
    a = np.loadtxt(f'{K}/{nom}_Nobins.txt'); gb = a[:, 0]; y = a[:, 1] / a[:, 4] * CONV
    C = np.zeros((len(gb), len(gb)))
    for l in open(f'{K}/{nom}_covmatrix.txt'):
        if l.startswith('#') or not l.strip(): continue
        v = list(map(float, l.split()[:7]))
        i = int(np.argmin(abs(gb - v[2]))); j = int(np.argmin(abs(gb - v[3]))); C[i, j] = v[4] / v[6] * CONV ** 2
    return gb, y, C
def chi(y, C, p, sel): d = (y - p)[sel]; return float(d @ np.linalg.solve(C[np.ix_(sel, sel)], d))
res = {}
for lab, nom in (('D1 GAMA', 'Fig-4-C1_RAR-GAMA-isolated'), ('D2 KiDS', 'Fig-4-5-C1_RAR-KiDS-isolated')):
    gb, y, C = lire_rar(nom)
    for dm in (0.0, -0.2, 0.2):
        Mgal = 10 ** (10.69 + dm) * MS; Rs = np.sqrt(G * Mgal / gb)
        M200 = moster(Mgal / 1.3); bST = biaisST(M200)
        for b in (bST, 0.0):
            P, _ = modeles(Mgal, Rs, b)
            sels = {'tout': np.arange(len(gb))}
            if lab.startswith('D2'): sels['R<=0,3'] = np.where(gb >= 7.56e-14)[0]
            for s, sel in sels.items():
                c = {k: chi(y, C, p, sel) for k, p in P.items()}
                print(f'{lab} [{s:6s}] dlogM={dm:+.1f} b={b:.2f} N={len(sel)} : ' + ' '.join(f'{k}={v:7.1f}' for k, v in c.items()) + f'  Delta_H = {c["H1"]-c["L"]:+.1f}')
                res[(lab, s, dm, round(b, 2) > 0)] = c
    print(f'   (R couverts pour logM=10,69 : {np.sqrt(G*10**10.69*MS/gb.max())/KPC:.0f} kpc a {np.sqrt(G*10**10.69*MS/gb.min())/KPC:.0f} kpc ; R200 = {R200of(moster(10**10.69*MS/1.3))/KPC:.0f} kpc)')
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
for bflag in (True, False):
    P3 = {k: [] for k in ('L', 'H1', 'H2', 'Lam')}
    for k in range(4):
        Mgal = 1.3 * 10 ** mids[k] * MS; M200 = moster(Mgal / 1.3); b = biaisST(M200) if bflag else 0.0
        P, _ = modeles(Mgal, Rss[k], b)
        for kk_ in P3: P3[kk_].append(P[kk_])
    P3 = {k: np.concatenate(v) for k, v in P3.items()}
    for s, sel in (('tout', np.arange(N)), ('R<=0,3', np.where(R3 <= 0.3 * MPC)[0])):
        c = {k: chi(y3, C3, p, sel) for k, p in P3.items()}
        print(f'D3 KiDS tranches [{s:6s}] b={"ST" if bflag else "0 "} N={len(sel)} : ' + ' '.join(f'{k}={v:7.1f}' for k, v in c.items()) + f'  Delta_H = {c["H1"]-c["L"]:+.1f}')
