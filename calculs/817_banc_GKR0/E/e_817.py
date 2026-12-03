# Dossier 817 -- E (banc GKR-0). python3 -I -B e_817.py > e_817_sortie.txt
import numpy as np, csv, glob, os
from scipy.optimize import brentq, minimize
from scipy.stats import chi2 as CHI2

G = 6.674e-11; MS = 1.989e30; KPC = 3.0857e19; PC = KPC / 1e3; MPC = 1e3 * KPC
A0 = 1.132e-10; B = 6 * A0; FPI = 4 * np.pi * G
H0 = 67.4; h = 0.674; RHOC = 3 * (H0 * 1e3 / MPC) ** 2 / (8 * np.pi * G)
OMC, OMM, FB = 0.264, 0.315, 0.157
SIGW = lambda lw: 16 / 3 * 3.625e-14 * lw * PC
U = 'donnees'

D = lambda y: y * (np.sqrt(1 + 9 * y * y) - 3 * y)
def ymn(t): return t * (3 * t - 9 * t * t / (np.sqrt(1 + 9 * t * t) + 1))
def y_of(gN): return brentq(lambda t: 2 * B * ymn(t) - gN, 0, 1e9, xtol=1e-300, rtol=1e-14, maxiter=1000)
def champs(gb):
    y = y_of(gb); d = D(y)
    return B * d, 2 * B ** 2 * (((1 + 9 * y * y) ** 1.5 - 1) / 27 - y ** 3 - d * d / 2)
def glaw(gN):
    y = y_of(gN); return B * (2 * y - D(y))
def f_tient(R, gb, pc, lw):
    gD, dP = champs(gb)
    if pc > gD: return False
    return (dP - gb * pc) / FPI - 2 * SIGW(lw) / R > 0
m = lambda x: np.log(1 + x) - x / (1 + x)
def cDM(M200): return 10 ** (0.905 - 0.101 * np.log10(M200 / MS * h / 1e12))
def R200of(M200): return (3 * M200 / (4 * np.pi * 200 * RHOC)) ** (1 / 3)
def Mc_enc(R, M200, c, bg=OMC * RHOC):
    R2 = R200of(M200); R3 = 3 * R2; rs = R2 / c
    if R <= R3: return M200 * m(R / rs) / m(c)
    return M200 * m(R3 / rs) / m(c) + 4 / 3 * np.pi * (R ** 3 - R3 ** 3) * bg
def moster(Ms):
    f = lambda l: np.log10(2 * 0.0351 / ((10 ** (l - 11.590)) ** -1.376 + (10 ** (l - 11.590)) ** 0.608) * 10 ** l) - np.log10(Ms / MS)
    return 10 ** brentq(f, 4, 19) * MS
def domaine(Rmin, gbof, M200, c, lw, n=900, Rmax=None, bg=OMC * RHOC):
    """premier R >= Rmin qui tient et R_eq (fin de l'intervalle contigu)"""
    Rmax = Rmax or 30 * R200of(M200)
    Rg = np.geomspace(Rmin, Rmax, n); ok = np.array([f_tient(R, gbof(R), G * Mc_enc(R, M200, c, bg) / R ** 2, lw) for R in Rg])
    if not ok.any(): return False, np.nan, np.nan
    i = int(np.argmax(ok)); j = i
    while j + 1 < n and ok[j + 1]: j += 1
    return True, Rg[i], Rg[j]

# ---------------- B : SPARC ----------------
def lire_mrt():
    out = {}
    for line in open(f'{U}/sparc/SPARC_Lelli2016c.mrt', encoding='latin-1'):
        f = line.split()
        if len(f) >= 18 and f[1].isdigit() and f[17].isdigit():
            out[f[0]] = dict(L=float(f[7]) * 1e9, MHI=float(f[13]) * 1e9, Q=int(f[17]))
    return out
def ajuste(R, V, eV, Vb2):
    eV = np.maximum(eV, 1.0)
    def chi(p):
        M200 = 10 ** p[0] * MS; c = 10 ** p[1]; rs = R200of(M200) / c
        Vh2 = G * M200 * m(R * KPC / rs) / m(c) / (R * KPC) / 1e6
        return np.sum((V - np.sqrt(np.maximum(Vb2 + Vh2, 0))) ** 2 / eV ** 2) + ((p[1] - np.log10(cDM(M200))) / 0.11) ** 2
    best = None
    for l0 in (9, 10.5, 12, 13.5):
        r = minimize(chi, [l0, 1.0], method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-4, maxiter=3000))
        r.x[0] = np.clip(r.x[0], 8, 14.5)
        if best is None or r.fun < best.fun: best = r
    return 10 ** best.x[0] * MS, 10 ** best.x[1]
def partie_B(Yd=0.5, Yb=0.7, lw=100, halo='fit', verbose=False):
    mrt = lire_mrt(); res = []
    for fn in sorted(glob.glob(f'{U}/sparc/rotmod/*_rotmod.dat')):
        nom = os.path.basename(fn).replace('_rotmod.dat', '')
        d = np.loadtxt(fn); R, V, eV, Vg, Vd, Vbu = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
        Vb2 = Yd * Vd * np.abs(Vd) + Yb * Vbu * np.abs(Vbu) + Vg * np.abs(Vg)
        if halo == 'fit': M200, c = ajuste(R, V, eV, Vb2)
        else:
            M200 = moster(0.5 * mrt[nom]['L'] * MS); c = cDM(M200)
        Rl = R[-1] * KPC; Mbl = max(Vb2[-1], 1e-6) * 1e6 * Rl / G
        gbof = lambda r: G * Mbl / r ** 2
        ok, Ri, Re = domaine(Rl, gbof, M200, c, lw)
        Mb = 0.5 * mrt[nom]['L'] * MS + 1.33 * mrt[nom]['MHI'] * MS
        res.append(dict(nom=nom, Q=mrt[nom]['Q'], ok=ok, Req=Re, M200=M200, c=c, Mb=Mbl, Mbcat=Mb, R200=R200of(M200)))
    return res

# ---------------- E/F : relation M200(M_b) ----------------
def relation(res):
    sel = [r for r in res if r['Q'] == 1]
    x = np.log10([r['Mbcat'] / MS for r in sel]); y = np.log10([r['M200'] / MS for r in sel])
    # regression de la mediane : moindres carres puis mediane glissante en controle
    p = np.polyfit(x, y, 1)
    resid = y - np.polyval(p, x)
    return p, np.median(resid), np.std(resid)

def main():
    print('=== B : SPARC, convention principale (halo ajuste, Yd=0,5, l_w=100 pc)')
    base = partie_B()
    n = len(base); nok = sum(r['ok'] for r in base); q1 = [r for r in base if r['Q'] == 1]; nq = sum(r['ok'] for r in q1)
    eta = np.array([r['Mbcat'] / (FB * r['M200']) for r in base])
    print(f'  f_cov = {nok}/{n} = {nok/n:.3f} ; Q=1 : {nq}/{len(q1)} = {nq/len(q1):.3f}')
    req = np.array([r['Req'] / r['R200'] for r in base if r['ok']]); reqk = np.array([r['Req'] / KPC for r in base if r['ok']])
    print(f'  R_eq/R200 mediane {np.median(req):.2f} ; R_eq mediane {np.median(reqk):.0f} kpc')
    print(f'  eta = M_b/(f_b M200) : mediane {np.median(eta):.3f}, quartiles {np.percentile(eta,25):.3f}-{np.percentile(eta,75):.3f}')
    echecs = [r['nom'] for r in base if not r['ok']]
    print(f'  non couvertes ({len(echecs)}) : ' + ' '.join(echecs))
    vB = 'SATISFAIT' if nok / n >= 0.9 and nq / len(q1) >= 0.9 else 'NON SATISFAIT'
    print('  CRITERE B :', vB)
    for lab, kw in (('V1 Moster', dict(halo='moster')), ('V2 l_w=30', dict(lw=30)), ('V3 Yd=0,6', dict(Yd=0.6))):
        rr = partie_B(**kw); k = sum(r['ok'] for r in rr); kq = sum(r['ok'] for r in rr if r['Q'] == 1)
        print(f'  {lab} : f_cov = {k}/{len(rr)} = {k/len(rr):.3f} ; Q=1 : {kq}/{len(q1)}')
    p, med, sd = relation(base)
    print(f'  relation (Q=1) : log M200 = {p[1]:.3f} + {p[0]:.3f} log M_b ; residu median {med:+.3f}, dispersion {sd:.2f} dex')
    M200rel = lambda Mb: 10 ** (np.polyval(p, np.log10(Mb / MS)) + med) * MS

    print('\n=== C : super-spirales (Di Teodoro 2023)')
    nC = 0; tot = 0
    for g in csv.DictReader(l for l in open('calculs/812_super_spirales_bis/donnees/diteodoro23_ar5iv_2e_extraction.csv') if not l.startswith('#')):
        Mb = (10 ** float(g['logMs_dec']) + 10 ** float(g['logMgas'])) * MS
        M200 = 10 ** float(g['logMh']) * MS; c = 10 ** float(g['logc'])
        RM = np.sqrt(G * Mb / A0)
        ok, Ri, Re = domaine(3 * RM, lambda r: G * Mb / r ** 2, M200, c, 100)
        tot += 1; nC += ok
        print(f"  {g['name']:9s} V={g['Vflat']:>4s} logMh={g['logMh']:>4s} eta={Mb/(FB*M200):.2f} : {'tient' if ok else 'ECHEC'}" + (f' R_eq={Re/KPC:.0f} kpc' if ok else ''))
    print(f'  {nC}/{tot} tiennent -> CRITERE C :', 'SATISFAIT' if nC >= 13 else 'NON SATISFAIT')

    print('\n=== D : groupes et amas, l_w = 100 pc')
    ng = nf = 0
    for g in csv.DictReader(l for l in open(f'{U}/donnees_web/gastaldello07_table4.csv') if not l.startswith('#')):
        rD = float(g['r_D_kpc']) * KPC; MD = float(g['M_D_1e13']) * 1e13 * MS; c = float(g['c_D']); fg = float(g['fgas_D'])
        Mst = float(g['LK_1e11']) * 1e11 * MS; Mbt = fg * MD + Mst
        if glaw(G * Mbt / rD ** 2) * rD ** 2 / G / MD >= 0.8: continue
        ng += 1; rs = rD / c; tient = False
        for R in np.geomspace(10 * KPC, rD, 1500):
            Mn = MD * m(R / rs) / m(c)
            if f_tient(R, G * (Mst * R ** 2 / (R + 5 * KPC) ** 2 + fg * Mn) / R ** 2, G * (1 - fg) * Mn / R ** 2, 100): tient = True; break
        nf += not tient
    na = nfa = 0
    for x in csv.DictReader(l for l in open(f'{U}/donnees_astro/contenu/07_amas_groupes_xcop/xcop_eckert19.csv') if not l.startswith('#')):
        R2 = float(x['R200_Mpc']) * MPC; M2 = float(x['MHSE200']) * 1e14 * MS; c = float(x['c200']); rs = R2 / c
        na += 1; tient = False
        for R in np.geomspace(10 * KPC, R2, 1500):
            Mn = M2 * m(R / rs) / m(c)
            if f_tient(R, G * 0.15 * Mn / R ** 2, G * 0.85 * Mn / R ** 2, 100): tient = True; break
        nfa += not tient
    print(f'  groupes : {nf}/{ng} figes ; X-COP : {nfa}/{na} figes -> CRITERE D :', 'SATISFAIT' if (nf == ng and nfa == na) else 'NON SATISFAIT')

    print('\n=== E : KiDS (Brouwer 2021, fig. 3)')
    K = f'{U}/donnees_astro/contenu/06_lentilles_brouwer_mistele/brouwer'
    bins = [8.5, 10.3, 10.6, 10.8]; mids = [9.4, 10.45, 10.7, 10.9]; conv = MS / PC ** 2 * 4 * G
    gobs = []; Rs = []; idx = {}; off = 0
    for k in range(4):
        a = np.loadtxt(f'{K}/Fig-3_Lensing-rotation-curves_Massbin-{k+1}.txt')
        Rs.append(a[:, 0] * MPC); gobs.append(a[:, 1] / a[:, 4] * conv); idx[bins[k]] = (off, a[:, 0]); off += len(a)
    N = off; C = np.zeros((N, N))
    for l in open(f'{K}/Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt'):
        if l.startswith('#') or not l.strip(): continue
        v = list(map(float, l.split()[:7])); oi, ri = idx[v[0]]; oj, rj = idx[v[1]]
        C[oi + int(np.argmin(abs(ri - v[2]))), oj + int(np.argmin(abs(rj - v[3])))] = v[4] / v[6] * conv ** 2
    Ci = np.linalg.inv(C); y = np.concatenate(gobs); chi = lambda pr: float((y - pr) @ Ci @ (y - pr))
    for hl, Mfun in (('SPARC', M200rel), ('Moster', lambda Mb: moster(Mb / 1.3))):
        L = []; W = []; Reqs = []
        for k in range(4):
            Mb = 1.3 * 10 ** mids[k] * MS; M200 = Mfun(Mb); c = cDM(M200); RM = np.sqrt(G * Mb / A0)
            ok, Ri, Re = domaine(3 * RM, lambda r: G * Mb / r ** 2, M200, c, 100, Rmax=30 * R200of(M200))
            Reqs.append(Re / KPC if ok else 0)
            for R in Rs[k]:
                gl = glaw(G * Mb / R ** 2); L.append(gl)
                W.append(gl if (ok and R <= Re) else G * (Mb + Mc_enc(R, M200, c)) / R ** 2)
        cL, cW = chi(np.array(L)), chi(np.array(W))
        print(f'  halo {hl:6s} : R_eq (kpc) = {[round(x) for x in Reqs]} ; chi2 loi = {cL:.1f} ; chi2 GKR-0 = {cW:.1f} ; delta = {cW-cL:+.1f} / N={N}')
        if hl == 'SPARC': vE = 'SATISFAIT' if cW - cL <= 10 else 'NON SATISFAIT'
    print('  CRITERE E :', vE)

    print('\n=== F : cosmologie (GSMF Baldry 2012, halo relation SPARC, l_w = 100 pc)')
    hr = 0.674 / 0.7; Mst_ = 10 ** 10.66 / hr ** 2; p1, a1, p2, a2 = 3.96e-3 * hr ** 3, -0.35, 0.79e-3 * hr ** 3, -1.47
    phi = lambda M: np.log(10) * np.exp(-M / Mst_) * (p1 * (M / Mst_) ** (a1 + 1) + p2 * (M / Mst_) ** (a2 + 1))
    vF = None
    for fac in (1.0, 1.5):
        for delta in (1, 10):
            Q = 0.0; rows = []
            for l in np.arange(8, 11.51, 0.1):
                Mb = fac * 10 ** l * MS; M200 = M200rel(Mb); c = cDM(M200); RM = np.sqrt(G * Mb / A0)
                ok, Ri, Re = domaine(3 * RM, lambda r: G * Mb / r ** 2, M200, c, 100, n=600, Rmax=100 * R200of(M200), bg=delta * OMC * RHOC)
                Rm = Re / MPC if ok else 0.0
                Q += phi(10 ** l) * 0.1 * 4 / 3 * np.pi * Rm ** 3
                if abs(l * 2 - round(l * 2)) < 1e-6: rows.append(f'{l:4.1f}:{Rm:5.2f}')
            ds = min(Q, 1) * 0.0745
            print(f'  M_b={fac}M* delta={delta:2d} : R_eq (Mpc) ' + ' '.join(rows) + f' -> Q = {Q:.3f} ; dsigma8/sigma8 = {ds:.4f}')
            if fac == 1.0 and delta == 1: vF = 'SATISFAIT' if (Q < 0.1 and ds <= 0.02) else 'NON SATISFAIT'
    print('  CRITERE F :', vF)

    print('\n=== Information : elliptique (halo Moster) contre disque (halo SPARC), R_eq en kpc')
    for l in (10.0, 10.5, 11.0, 11.5):
        Mb = 10 ** l * MS; RM = np.sqrt(G * Mb / A0); out = []
        for lab, M200 in (('disque', M200rel(Mb)), ('elliptique', moster(Mb))):
            ok, Ri, Re = domaine(3 * RM, lambda r: G * Mb / r ** 2, M200, cDM(M200), 100)
            out.append(f"{lab} {'%.0f' % (Re/KPC) if ok else 'fige'}")
        print(f'  logMb={l} : ' + ' ; '.join(out))

main()
