# Points de 832 (copie E, avec r) -- genere par e_833
# Dossier 832 -- E. python3 -I -B e_832.py > e_832_sortie.txt
import numpy as np, csv, glob, os, itertools
from scipy.integrate import quad
src = open('calculs/817_banc_GKR0/E/e_817.py').read()
src = src[:src.rstrip().rfind('main()')]
exec(src)
OMB = 0.049; CL = 2.998e8; KMS = 1e3
U = 'donnees'

def nfw(M200, c):
    R2 = R200of(M200); rs = R2 / c; rhos = M200 / (4 * np.pi * rs ** 3 * m(c))
    rho = lambda r: rhos / ((r / rs) * (1 + r / rs) ** 2)
    M = lambda r: M200 * m(r / rs) / m(c)
    phi = lambda r: -4 * np.pi * G * rhos * rs ** 3 * np.log(1 + r / rs) / r
    return rho, M, phi, R2

def sigma_jeans(r, rho, Mtot, rmax):
    if r >= rmax: return 0.0
    I = quad(lambda x: rho(x) * G * Mtot(x) / x ** 2, r, rmax, limit=200)[0]
    return np.sqrt(max(I / rho(r), 0.0))

P = []  # (zone, dict)
def ajoute(zone, rho_c, sig, gb, gN, ratio, phi, z, vir, r=np.nan):
    P.append((zone, dict(r=r, rho=rho_c, sig=sig, gb=gb, gN=gN, lrho=np.log10(rho_c), lsig=np.log10(sig / KMS) if sig > 0 else -np.inf,
                         lgb=np.log10(gb / A0) if gb > 0 else -np.inf, lgN=np.log10(gN / A0) if gN > 0 else -np.inf,
                         lrat=np.log10(ratio), lphi=np.log10(abs(phi) / CL ** 2) if phi != 0 else -np.inf,
                         lpsd=np.log10(rho_c / (sig / KMS) ** 3) if sig > 0 else np.inf, z=z, vir=float(vir))))

# ---- A1 SPARC
mrt = lire_mrt()
for fn in sorted(glob.glob(f'{U}/sparc/rotmod/*_rotmod.dat')):
    nom = os.path.basename(fn).replace('_rotmod.dat', '')
    d = np.loadtxt(fn); R, Vg, Vd, Vbu = d[:, 0] * KPC, d[:, 3], d[:, 4], d[:, 5]
    Vb2 = (0.5 * Vd * np.abs(Vd) + 0.7 * Vbu * np.abs(Vbu) + Vg * np.abs(Vg)) * 1e6
    M200 = moster(0.5 * mrt[nom]['L'] * MS); c = cDM(M200)
    rho, Mc, phi, R2 = nfw(M200, c); f = 0.843
    Mb_last = max(Vb2[-1], 1.0) * R[-1] / G
    Mbof = lambda r: np.interp(r, R, np.maximum(Vb2, 1.0) * R / G) if r <= R[-1] else Mb_last
    Mtot = lambda r: f * Mc(r) + Mbof(r)
    for i, r in enumerate(R):
        gb = max(Vb2[i], 1.0) / r; Mb = max(Vb2[i], 1.0) * r / G
        s = sigma_jeans(r, lambda x: f * rho(x), Mtot, 3 * R2)
        ajoute('A1', f * rho(r), s, gb, gb + G * f * Mc(r) / r ** 2, Mb / (f * Mc(r)), f * phi(r) - G * Mb_last / r, 0.0, r <= R2, r=r)

# ---- A2 KiDS
K = f'{U}/donnees_astro/contenu/06_lentilles_brouwer_mistele/brouwer'
zK = 0.2
for k, lm in enumerate([9.4, 10.45, 10.7, 10.9]):
    Rk = np.loadtxt(f'{K}/Fig-3_Lensing-rotation-curves_Massbin-{k+1}.txt')[:, 0] * MPC
    Ms = 10 ** lm * MS; Mb = 1.3 * Ms; M200 = moster(Ms); c = cDM(M200)
    rho, Mc, phi, R2 = nfw(M200, c); bg = OMC * RHOC
    Mtot = lambda r: Mc_enc(r, M200, c) + Mb
    for r in Rk:
        rc = rho(r) if r <= 3 * R2 else bg
        s = sigma_jeans(r, rho, Mtot, 3 * R2) if r <= R2 else 0.0
        ph = phi(min(r, 3 * R2)) - G * Mb / r
        ajoute('A2', rc, s, G * Mb / r ** 2, G * (Mb + Mc_enc(r, M200, c)) / r ** 2, Mb / Mc_enc(r, M200, c), ph, zK, r <= R2, r=r)

# ---- P1 lineaire
for z in [1100, 100, 30, 10]:
    for lc in np.geomspace(0.1, 100, 13):
        R = lc * MPC / (2 * (1 + z)); dz = 0.8 * (lc / 16) ** -0.8 / (1 + z)
        rb = OMB * RHOC * (1 + z) ** 3; rc = OMC * RHOC * (1 + z) ** 3
        gb = 4 * np.pi / 3 * G * rb * dz * R; gc = gb * OMC / OMB
        ajoute('P1', rc * (1 + dz), 0.0, gb, gb + gc, OMB / OMC, (gb + gc) * R, z, False, r=R)

# ---- P2 Lyman-alpha
for z in [2, 3, 4, 5]:
    for opd in [1, 2, 5, 10]:
        for lc in [0.1, 0.5, 1, 2]:
            for s in [0.0, 20.0]:
                R = lc * MPC / (2 * (1 + z)); dl = opd - 1
                rb = OMB * RHOC * (1 + z) ** 3; rc = OMC * RHOC * (1 + z) ** 3
                gb = 4 * np.pi / 3 * G * rb * dl * R; gc = gb * OMC / OMB
                ajoute('P2', rc * opd, s * KMS, gb, gb + gc, OMB / OMC, (gb + gc) * R, z, False, r=R)

# ---- P3 X-COP
def requis(zone, Mtot_of, rho_of, phi_of, Mb_of, r, Rmax, z):
    Mh = Mtot_of(r); Mb = Mb_of(r); Ml = glaw(G * Mb / r ** 2) * r ** 2 / G
    Mreq = Mh - Ml
    if Mreq <= 0.2 * Mh: return False
    fr = Mreq / Mh; s = sigma_jeans(r, rho_of, Mtot_of, Rmax)
    ajoute(zone, fr * rho_of(r), s, G * Mb / r ** 2, G * Mh / r ** 2, Mb / Mreq, phi_of(r), z, True, r=r)
    return True
nx = nin = 0
for x in csv.DictReader(l for l in open(f'{U}/donnees_astro/contenu/07_amas_groupes_xcop/xcop_eckert19.csv') if not l.startswith('#')):
    M2 = float(x['MHSE200']) * 1e14 * MS; c = float(x['c200']); rho, M, phi, R2 = nfw(M2, c)
    R5 = float(x['R500_Mpc']) * MPC; f5, f2 = float(x['fgas500']), float(x['fgas200'])
    for r, fg in ((0.1 * R5, f5), (R5, f5), (R2, f2)):
        nx += 1; nin += requis('P3', M, rho, phi, lambda q, fg=fg: (fg + 0.02) * M(q), r, 3 * R2, float(x['z']))
print(f'P3 : {nin}/{nx} points avec deficit > 20 %')
ng = nin = 0
for g in csv.DictReader(l for l in open(f'{U}/donnees_web/gastaldello07_table4.csv') if not l.startswith('#')):
    rD = float(g['r_D_kpc']) * KPC; MD = float(g['M_D_1e13']) * 1e13 * MS; c = float(g['c_D']); fg = float(g['fgas_D'])
    Mst = float(g['LK_1e11']) * 1e11 * MS; rs = rD / c; rhos = MD / (4 * np.pi * rs ** 3 * m(c))
    rho = lambda r, rhos=rhos, rs=rs: rhos / ((r / rs) * (1 + r / rs) ** 2)
    M = lambda r, MD=MD, rs=rs, c=c: MD * m(r / rs) / m(c)
    phi = lambda r, rhos=rhos, rs=rs: -4 * np.pi * G * rhos * rs ** 3 * np.log(1 + r / rs) / r
    ng += 1; nin += requis('P4', M, rho, phi, lambda q, fg=fg, Mst=Mst, M=M: fg * M(q) + Mst, rD, 5 * rD, 0.0)
print(f'P4 : {nin}/{ng} groupes avec deficit > 20 %')

