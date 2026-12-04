# 843 outside the protocol : reliable isolation zone (R <= 0.3 Mpc) and comparison with the LCDM model built the same way
import io, contextlib, numpy as np
s = open('e_843.py').read().split("print('\\nPart C")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(s)
def modGL(Mgal, Rs, b):
    M200 = moster(Mgal / 1.3); Rw, _ = RG(Mgal, M200)
    f = {'L': lambda r: Mph(Mgal, r), 'G': lambda r: Mph(Mgal, r) if r <= Rw else Mgal + MNFW(r, M200), 'Lam': lambda r: Mgal + MNFW(r, M200)}
    d2 = DS2h(Rs, b); return {k: 4 * G * (DSigma(v, Rs) + d2) for k, v in f.items()}
Rs = np.sqrt(G * Mg / gbK); P = modGL(Mg, Rs, biaisST(M2)); sel = np.where(gbK >= 7.56e-14)[0]
print('D2 KiDS R<=0.3 Mpc :', {k: round(chi(yK, CK, v, sel), 1) for k, v in P.items()})
print('D2 whole KiDS      :', {k: round(chi(yK, CK, v, np.arange(len(gbK))), 1) for k, v in P.items()})
PL = {k: [] for k in ('L', 'G', 'Lam')}
for k in range(4):
    Mgal = 1.3 * 10 ** mids[k] * MS; P = modGL(Mgal, Rss[k], biaisST(moster(Mgal / 1.3)))
    for kk_ in PL: PL[kk_].append(P[kk_])
PL = {k: np.concatenate(v) for k, v in PL.items()}; sel3 = np.where(R3 <= 0.3 * MPC)[0]
print('D3 R<=0,3 Mpc      :', {k: round(chi(y3, C3, v, sel3), 1) for k, v in PL.items()})
