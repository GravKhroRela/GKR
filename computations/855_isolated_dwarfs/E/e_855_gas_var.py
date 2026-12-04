# Study 855 -- E. python3 -I -B e_855.py > e_855_output.txt
import csv, numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
exec(open('computations/847_spheroidal_dwarfs/E/e_847.py').read().split("# --- data")[0])
h = 0.674; RHOC = 3 * (67.4e3 / (1e3 * KPC)) ** 2 / (8 * np.pi * G)
mf = lambda x: np.log(1 + x) - x / (1 + x)
def mstar_of(M200): return M200 * 2 * 0.0351 / ((M200 / 10 ** 11.590 / MS) ** -1.376 + (M200 / 10 ** 11.590 / MS) ** 0.608)
def M200_of(Ms): return 10 ** brentq(lambda l: np.log(mstar_of(10 ** l * MS) / Ms), 7, 13) * MS
def sig_fige(M200, rh):
    R2 = (3 * M200 / (4 * np.pi * 200 * RHOC)) ** (1 / 3); c = 10 ** (0.905 - 0.101 * np.log10(M200 / MS * h / 1e12)); rs = R2 / c
    r12 = 4 / 3 * rh; Mr = M200 * mf(r12 / rs) / mf(c)
    return np.sqrt(Mr / MS / (930 * r12 / PC))
PB = lambda Ms: 1 - np.exp(-0.1 * Ms / MS * (1e-5 - 1e-7) / np.log(1e5))
rows = [r for r in csv.DictReader(l for l in open('data/astro/isolated_855.csv') if not l.startswith('#'))]
chiF = chiL = 0.0; nS = okS = 0
print(' name         P_birth  sig_obs     law(ML1-3)       frozen(-0.5/0/+0.5 dex)  predicted state')
for r in rows:
    Ms2 = 10 ** float(r['logMs']) * MS; MHI = 10 ** float(r['logMHI']) * MS if r['logMHI'] else 0.0
    a = float(r['rh']) * PC; so = float(r['sig']); em, ep = float(r['em']), float(r['ep'])
    sL = [sig_iso(Ms2 * k / 2 + 0.25 * 1.33 * MHI, a) / KMS for k in (1, 3)]
    M2 = M200_of(Ms2 / MS * MS); sF = [sig_fige(M2 * 10 ** d, a) for d in (-0.5, 0, 0.5)]
    P = PB(Ms2)
    def chi(lo, hi):
        if so < lo: return ((lo - so) / ep) ** 2
        if so > hi: return ((so - hi) / em) ** 2
        return 0.0
    cL = chi(*sL); cF = chi(min(sF), max(sF))
    etat = 'frozen' if P < 0.5 else 'soft'
    if P < 0.5: chiF += cF; chiL += cL
    else:
        nS += 1; okS += cL <= 4
    print(f" {r['nom']:12s} {P:5.2f}   {so:5.1f}   {sL[0]:5.1f}-{sL[1]:5.1f} (chi2 {cL:5.1f})   {sF[0]:5.1f}/{sF[1]:5.1f}/{sF[2]:5.1f} (chi2 {cF:5.1f})   {etat}")
I1 = chiF <= chiL + 4; I2 = (okS >= 0.75 * nS) if nS else True
print(f'\nI1 (dwarfs predicted frozen) : chi2 frozen = {chiF:.1f} ; chi2 law = {chiL:.1f} -> {"OK" if I1 else "ECHEC"}')
print(f'I2 (dwarfs predicted soft) : law within 2 sigma for {okS}/{nS} -> {"OK" if I2 else "ECHEC"}')
print('VERDICT :', 'ISOLATED-OK' if I1 and I2 else ('ISOLATED-PARTIAL' if I1 or I2 else 'ISOLATED-NO'))
