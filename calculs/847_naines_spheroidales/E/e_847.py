# Dossier 847 -- E. python3 -I -B e_847.py > e_847_sortie.txt
import csv, numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp, quad
from scipy.stats import spearmanr
G = 6.674e-11; MS = 1.989e30; PC = 3.0857e16; KPC = 1e3 * PC; KMS = 1e3; GYR = 3.156e16
A0 = 1.132e-10; B = 6 * A0
Dy = lambda y: y * (np.sqrt(1 + 9 * y * y) - 3 * y)
def glaw(gN):
    if gN <= 0: return 0.0
    y = brentq(lambda t: 2 * B * (t - Dy(t)) - gN, 0, 1e9, xtol=1e-300, rtol=1e-12); return B * (2 * y - Dy(y))
def gN_of(g): return brentq(lambda x: glaw(x) - g, g * 1e-8, g, rtol=1e-12)          # inverse de la loi
# --- viriel exact pour une Plummer (a = rayon projete de demi-lumiere)
def sig_iso(Mb, a):
    def integrand(lx):
        r = a * np.exp(lx); Mr = Mb * r ** 3 / (r * r + a * a) ** 1.5
        rho = 3 * Mb / (4 * np.pi * a ** 3) * (1 + r * r / (a * a)) ** -2.5
        return 4 * np.pi * r ** 3 * rho * r * glaw(G * Mr / r ** 2)
    I = quad(integrand, np.log(1e-4), np.log(1e4), limit=400)[0]
    return np.sqrt(I / (3 * Mb))
# --- donnees
rows = [r for r in csv.DictReader(l for l in open('donnees/donnees_astro/dsph_847.csv') if not l.startswith('#'))]
# --- transformation ICRS -> galactocentrique
AG = np.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
               [ 0.4941094278755837, -0.4448296299600112,  0.7469822444972189],
               [-0.8676661490190047, -0.1980763734312015,  0.4559837761750669]])
R0 = 8.122; VSUN = np.array([12.9, 245.6, 7.78]); K474 = 4.740470446
def galcen(ra, dec, D, pmra, pmdec, vlos):
    a, d = np.radians(ra), np.radians(dec)
    rh = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    ea = np.array([-np.sin(a), np.cos(a), 0.0]); ed = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    v = vlos * rh + K474 * D * (pmra * ea + pmdec * ed)
    x = AG @ (D * rh); vg = AG @ v
    return np.array([x[0] - R0, x[1], x[2] + 0.0208]), vg + VSUN
VC = 200.0                                                     # km/s ; potentiel logarithmique (phase souple de la Voie lactee)
KPCKMS_GYR = 1.0227                                            # 1 km/s = 1,0227 kpc/Gyr
def orbite(x, v, T=-6.0):
    def f(t, y):
        r2 = y[0] ** 2 + y[1] ** 2 + y[2] ** 2
        acc = -(VC * KPCKMS_GYR) ** 2 * y[:3] / r2
        return np.concatenate([y[3:], acc])
    s = solve_ivp(f, [0, T], np.concatenate([x, v * KPCKMS_GYR]), rtol=1e-10, atol=1e-10, max_step=0.002, dense_output=True)
    return s.t, np.sqrt((s.y[:3] ** 2).sum(0))
print('Dossier 847 -- naines spheroidales sous R841 (phase souple)')
print(f'  controle loi : g/sqrt(gN a0) a gN = 1e-4 a0 : {glaw(1e-4*A0)/np.sqrt(1e-4)/A0:.4f}')
res = []
print('\nA/B. Viriel exact, loi isolee (cas le plus favorable)')
print('  nom        sig_obs   sig_iso(ML=1/2/3)       verdict A    f_req (M/L=2)')
for r in rows:
    Ms2 = 10 ** float(r['logMs']) * MS; a = float(r['rh_sph']) * PC
    so, se = float(r['sig']), max(float(r['sig_em']), float(r['sig_ep']))
    s1, s2, s3 = [sig_iso(Ms2 * k / 2, a) / KMS for k in (1, 2, 3)]
    okA = so <= s3 + 2 * se
    freq = brentq(lambda f: sig_iso(Ms2 * f, a) / KMS - so, 1e-3, 1e4)
    rec = dict(nom=r['nom'], so=so, se=se, s2=s2, s3=s3, okA=okA, freq=freq, Mb=Ms2, a=a)
    res.append(rec)
    print(f"  {r['nom']:10s} {so:5.2f}±{se:4.2f}   {s1:5.2f} {s2:5.2f} {s3:5.2f}   {'succes' if okA else 'ECHEC':8s}   {freq:7.1f}")
print('\nC. Hypothese H-T (marees, hors equilibre)')
print('  nom        dGC(calc/LVDB)  peri(calc/Pace)  t_depuis_peri(Gyr)  t_cr(Myr)  rt/rh(iso)  rt/rh(EFE)  H-T viable')
for rec, r in zip(res, rows):
    x, v = galcen(float(r['ra']), float(r['dec']), float(r['D']), float(r['pmra']), float(r['pmdec']), float(r['vlos']))
    t, rr = orbite(x, v)
    i = np.where((rr[1:-1] < rr[:-2]) & (rr[1:-1] < rr[2:]))[0] + 1
    tp = -t[i[0]] if len(i) else np.nan; rp_calc = rr[i[0]] if len(i) else rr.min()
    rp = float(r['rperi']) * KPC
    Mh = (VC * KMS) ** 2 * rp / G
    rhalf3 = 1.305 * rec['a']; gNi = G * rec['Mb'] / 2 / rhalf3 ** 2
    Meff_iso = rec['Mb'] * glaw(gNi) / gNi
    ge = (VC * KMS) ** 2 / rp; Meff_efe = rec['Mb'] * ge / gN_of(ge)
    rt_iso = rp * (Meff_iso / (2 * Mh)) ** (1 / 3); rt_efe = rp * (min(Meff_iso, Meff_efe) / (2 * Mh)) ** (1 / 3)
    tcr = rec['a'] / (rec['so'] * KMS) / GYR * 1e3
    q_iso, q_efe = rt_iso / rec['a'], rt_efe / rec['a']
    viable = (min(q_iso, q_efe) <= 2) and (tp * 1e3 <= 5 * tcr)
    rec.update(q=q_efe, tp=tp, tcr=tcr, ge=(VC * KMS) ** 2 / (float(r['dGC']) * KPC), gint=glaw(gNi), peri=float(r['rperi']), HT=viable)
    print(f"  {rec['nom']:10s} {np.linalg.norm(x):6.1f}/{float(r['dGC']):6.1f}   {rp_calc:6.1f}/{float(r['rperi']):5.1f}      {tp:6.2f}            {tcr:5.1f}      {q_iso:5.2f}       {q_efe:5.2f}      {'oui' if viable else 'non'}")
print('\nD. Lecture figee (GR + poussiere), information')
h = 0.674
def mf(c): return np.log(1 + c) - c / (1 + c)
for rec in res:
    rh = 4 / 3 * rec['a']; Mw = 930 * rec['so'] ** 2 * rh / PC * MS
    def MNFW_r(M200):
        R200 = (3 * M200 / (4 * np.pi * 200 * 3 * (67.4e3 / (1e6 * PC)) ** 2 / (8 * np.pi * G))) ** (1 / 3)
        c = 10 ** (1.025 - 0.097 * np.log10(M200 / MS / (1e12 / h))); rs = R200 / c
        return M200 * mf(rh / rs) / mf(c), R200, c, rs
    lM = brentq(lambda l: np.log(MNFW_r(10 ** l * MS)[0] / Mw), 6, 13)
    M200 = 10 ** lM * MS; _, R200, c, rs = MNFW_r(M200)
    xs = np.linspace(0.1, 10, 2000) * rs; vm = np.sqrt(G * M200 * np.array([mf(xx / rs) for xx in xs]) / mf(c) / xs).max() / KMS
    print(f"  {rec['nom']:10s} M_wolf = {Mw/MS:.2e} ; M_dyn/M_b(M/L=2) = {Mw/rec['Mb']:6.1f} ; NFW : M200 = 10^{lM:.2f}, c = {c:.1f}, Vmax = {vm:4.1f} km/s")
print('\nE. Separateurs (I, n = 8)')
dl = np.array([np.log10(r_['so'] / r_['s2']) for r_ in res])
for lab, arr in (('rt/rh', [r_['q'] for r_ in res]), ('Sigma_b', [r_['Mb'] / (2 * np.pi * r_['a'] ** 2) / MS * PC ** 2 for r_ in res]),
                 ('g_ext/g_int', [r_['ge'] / r_['gint'] for r_ in res]), ('r_peri', [r_['peri'] for r_ in res])):
    rho, p = spearmanr(arr, dl)
    print(f'  {lab:12s} : rho = {rho:+.2f} (p = {p:.3f}) ; valeurs = ' + ', '.join(f"{v_:.3g}" for v_ in arr))
print('  log(sig_obs/sig_iso(M/L=2)) = ' + ', '.join(f"{r_['nom']}:{d_:+.2f}" for r_, d_ in zip(res, dl)))
nA = sum(r_['okA'] for r_ in res); fails = [r_ for r_ in res if not r_['okA']]
v = 'NAINES-OK' if nA == len(res) else ('NAINES-PARTIEL' if all(r_['HT'] for r_ in fails) else 'NAINES-ECHEC')
print(f"\nVERDICT : {v} (A : {nA}/{len(res)} ; echecs : {', '.join(r_['nom'] + (' [H-T viable]' if r_['HT'] else ' [H-T non viable]') for r_ in fails)})")
