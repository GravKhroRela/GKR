# Study 843 -- E. python3 -I -B e_843.py > e_843_output.txt
import io, contextlib, glob, os, numpy as np
from scipy.optimize import brentq
s = open('computations/839_splashback/E/e_839.py').read()
with contextlib.redirect_stdout(io.StringIO()):
    exec(s.split("Mg = 10 ** 10.69")[0])
    d3 = open('computations/838_lensing_plateau/E/e_838.py').read()
    exec(d3[d3.index('# --- D3 : KiDS in bins'):d3.index('y3 = np.concatenate(ys); R3 = np.concatenate(Rss)')] + 'y3 = np.concatenate(ys); R3 = np.concatenate(Rss)\n')
Mph = lambda Mb, r: glaw(G * Mb / r ** 2) * r ** 2 / G
def RG(Mb, M200):
    f = lambda r: Mph(Mb, r) - (Mb + MNFW(r, M200))
    rr_ = np.geomspace(0.01 * R200of(M200), 30 * R200of(M200), 400); v = np.array([f(r) for r in rr_])
    idx = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]
    if len(idx) == 0: return np.nan, ('M_ph > M everywhere' if v[0] > 0 else 'M_ph < M everywhere')
    i = idx[-1]; return brentq(f, rr_[i], rr_[i + 1]), f'{len(idx)} croisement(s)'
print('Partie A -- R_G/R200 (M_b = 1,3 M_*)')
for lm in (9, 10, 10.5, 11):
    Ms = 10 ** lm * MS; M2 = moster(Ms); r, n = RG(1.3 * Ms, M2)
    print(f'  log M* = {lm} : R_G/R200 = {r/R200of(M2):.3f} ({n}) ; R200 = {R200of(M2)/KPC:.0f} kpc')
Mg = 10 ** 10.69 * MS; M2 = moster(Mg / 1.3); rG, n = RG(Mg, M2)
print(f'  mean KiDS galaxy : R_G/R200 = {rG/R200of(M2):.3f} ({n})')
def modG(Mgal, Rs, b):
    M200 = moster(Mgal / 1.3); Rw, _ = RG(Mgal, M200)
    ML = lambda r: Mph(Mgal, r); MGf = lambda r: Mph(Mgal, r) if r <= Rw else Mgal + MNFW(r, M200)
    d2 = DS2h(Rs, b)
    return {'L': 4 * G * (DSigma(ML, Rs) + d2), 'G': 4 * G * (DSigma(MGf, Rs) + d2)}
print('\nPartie B')
gbG, yG, CG = lire_rar('Fig-4-C1_RAR-GAMA-isolated'); gbK, yK, CK = lire_rar('Fig-4-5-C1_RAR-KiDS-isolated')
for bflag in (True, False):
    out = []
    for lab, gb, y, C in (('D1', gbG, yG, CG), ('D2', gbK, yK, CK)):
        Rs = np.sqrt(G * Mg / gb); P = modG(Mg, Rs, biaisST(M2) if bflag else 0.0)
        for fs in (1.0, 1.3):
            bo = np.where(Rs > 0.3 * MPC, fs, 1.0); cL = chi(y, C, P['L'] * bo, np.arange(len(gb))); cG = chi(y, C, P['G'] * bo, np.arange(len(gb)))
            out.append(f'{lab} f={fs}: L={cL:6.1f} G={cG:6.1f} d={cG-cL:+6.1f}')
    PL, PG = [], []
    for k in range(4):
        Mgal = 1.3 * 10 ** mids[k] * MS; P = modG(Mgal, Rss[k], biaisST(moster(Mgal / 1.3)) if bflag else 0.0); PL.append(P['L']); PG.append(P['G'])
    PL, PG = np.concatenate(PL), np.concatenate(PG)
    for fs in (1.0, 1.3):
        bo = np.where(R3 > 0.3 * MPC, fs, 1.0); cL = chi(y3, C3, PL * bo, np.arange(N)); cG = chi(y3, C3, PG * bo, np.arange(N))
        out.append(f'D3 f={fs}: L={cL:6.1f} G={cG:6.1f} d={cG-cL:+6.1f}')
    print(f' b={"ST" if bflag else "0 "} | ' + ' | '.join(out))
print('\nPart C -- SPARC')
U = 'data'; Lmap = {}
for line in open(f'{U}/sparc/SPARC_Lelli2016c.mrt', encoding='latin-1'):
    f = line.split()
    if len(f) >= 18 and f[1].isdigit() and f[17].isdigit(): Lmap[f[0]] = float(f[7]) * 1e9
tot = ins = 0; nob = 0
for fn in glob.glob(f'{U}/sparc/rotmod/*_rotmod.dat'):
    nom = os.path.basename(fn).replace('_rotmod.dat', ''); d = np.loadtxt(fn); R = d[:, 0] * KPC
    Vb2 = (0.5 * d[:, 4] * np.abs(d[:, 4]) + 0.7 * d[:, 5] * np.abs(d[:, 5]) + d[:, 3] * np.abs(d[:, 3])) * 1e6
    Mb = max(Vb2[-1], 1.0) * R[-1] / G; M200 = moster(0.5 * Lmap[nom] * MS); rg, n = RG(Mb, M200)
    tot += len(R)
    if np.isnan(rg): nob += 1; ins += len(R) if 'M_ph > M everywhere' in n else 0
    else: ins += int((R < rg).sum())
print(f'  points within R_G : {ins}/{tot} = {ins/tot:.3f} ; galaxies without crossing : {nob}')
