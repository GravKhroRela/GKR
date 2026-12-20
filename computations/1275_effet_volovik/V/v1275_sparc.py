# v1275_sparc.py -- Q4 : residus SPARC a la loi GKR (w = 0) sous 1e-3 a0, predictions pour w>0, borne sur w
import numpy as np, glob, os
from scipy.optimize import brentq
OUT = '/home/claude/dossiers/1275_effet_volovik/V/v1275_sparc_out.txt'
lines = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); lines.append(s)

a0_SI = 1.132e-10; kpc = 3.0857e19; c_kms = 2.99792458e5
Yd, Yb = 0.5, 0.7
B = 6.0
def K0(y): return 3*(np.sqrt(1/9 + y*y) - y)
def h(a):
    a = np.minimum(a, 1.0); return np.sqrt(1 - a*a) - a*np.arccos(a)
def Kw(y, w):
    # forme fermee du noyau P3 (beta=pi/2) : K_w = K_0 - (6w/pi) h(y/w), exacte a ~1e-5 pres
    # (verifiee contre l'integrale exacte dans v1275_loi_out.txt, section iii)
    y = np.asarray(y, float)
    if w <= 0: return K0(y)
    return K0(y) - 6*w/np.pi*h(y/w)
YG = np.logspace(-9, 3, 40001)
def gobs_w(gb, w):  # g_obs (unites a0) pour g_b donne, par interpolation monotone en y
    K = Kw(YG, w); GB = 2*B*YG*(1 - K); GO = GB + B*YG*K
    return 10**np.interp(np.log10(gb), np.log10(GB), np.log10(GO))
LG = np.linspace(-8, 0, 1601)
def devgrid(w):
    return np.log10(gobs_w(10**LG, w)/gobs_w(10**LG, 0.0))

# --- table des galaxies
T = {}
for l in open('/home/claude/gkr/data/sparc/SPARC_Lelli2016c.mrt').read().splitlines()[98:]:
    t = l.split()
    if len(t) < 18: continue
    name = t[0]; inc = float(t[5]); Q = int(t[17])
    T[name] = (inc, Q)
P(f'galaxies dans la table : {len(T)}')
rows = []
for f in sorted(glob.glob('/home/claude/gkr/data/sparc/rotmod/*_rotmod.dat')):
    name = os.path.basename(f).replace('_rotmod.dat', '')
    inc, Q = T[name]
    if Q > 2 or inc < 30: continue
    d = np.loadtxt(f)
    R, V, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    for i in range(len(R)):
        if V[i] <= 0 or R[i] <= 0 or eV[i]/V[i] > 0.10: continue
        gb = (Yd*Vd[i]*abs(Vd[i]) + Yb*Vb[i]*abs(Vb[i]) + Vg[i]*abs(Vg[i]))*1e6/(R[i]*kpc)/a0_SI
        go = V[i]**2*1e6/(R[i]*kpc)/a0_SI
        if gb <= 0: continue
        rows.append((name, gb, go, 2*eV[i]/V[i]/np.log(10)))
names = np.array([r[0] for r in rows]); gb = np.array([r[1] for r in rows])
go = np.array([r[2] for r in rows]); sl = np.array([r[3] for r in rows])
P(f'points retenus (Q<=2, i>=30, errV/V<=0.1, g_b>0) : {len(gb)} dans {len(set(names))} galaxies')
res = np.log10(go) - np.log10(gobs_w(gb, 0.0))
P(f'residu global : moyenne {res.mean():+.4f} dex, ecart-type {res.std():.4f} dex')
P(f'points sous 1e-3 a0 : {np.sum(gb<1e-3)} ; sous 1e-4 a0 : {np.sum(gb<1e-4)} ; min g_b = {gb.min():.3e} a0')
P('galaxies ayant des points sous 1e-3 a0 :', sorted(set(names[gb < 1e-3])))

hyp = [('v/c, v=600', 600/c_kms), ('v/3c, v=600', 200/c_kms), ('v/c, v=50', 50/c_kms),
       ('v/3c, v=50', 50/3/c_kms), ('(v/c)^2, v=600', (600/c_kms)**2)]
grids = {lab: devgrid(w) for lab, w in hyp}

P('\n# bins de 0.2 dex en log10(g_b/a0) ; residu moyen, erreur moyenne propagee sigma/sqrt(N) (mesure),')
P('#  dispersion/sqrt(N), N, N_gal ; puis deviation predite moyenne (dex) par hypothese')
edges = np.arange(-4.4, -0.99, 0.2)
hdr = 'bin           N  Ngal   resid   err_mes  err_disp | ' + ' | '.join(f'{lab:>14s}' for lab, _ in hyp)
P(hdr)
binres = []
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (np.log10(gb) >= lo) & (np.log10(gb) < hi)
    n = m.sum()
    if n == 0:
        P(f'[{lo:+.1f},{hi:+.1f})  0'); continue
    r = res[m].mean(); em = np.sqrt(np.sum(sl[m]**2))/n
    ed = res[m].std(ddof=1)/np.sqrt(n) if n > 1 else np.nan
    pr = [np.interp(np.log10(gb[m]), LG, grids[lab]).mean() for lab, _ in hyp]
    binres.append((lo, hi, n, r, em, ed, m))
    P(f'[{lo:+.1f},{hi:+.1f}) {n:4d} {len(set(names[m])):4d}  {r:+.4f}  {em:.4f}  {ed:.4f} | ' + ' | '.join(f'{p:+14.4f}' for p in pr))

# --- SPARC n'a aucun point retenu sous 1e-3 a0 : on regarde aussi l'echantillon sans coupure
allgb=[]
for f in sorted(glob.glob('/home/claude/gkr/data/sparc/rotmod/*_rotmod.dat')):
    d = np.loadtxt(f); R, Vg, Vd, Vb = d[:, 0], d[:, 3], d[:, 4], d[:, 5]
    g = (Yd*Vd*np.abs(Vd) + Yb*Vb*np.abs(Vb) + Vg*np.abs(Vg))*1e6/(R*kpc)/a0_SI
    allgb += list(g[(R > 0)])
allgb = np.array(allgb)
P(f'\nsans aucune coupure : {len(allgb)} points, g_b>0 : {np.sum(allgb>0)}, min g_b>0 = {allgb[allgb>0].min():.3e} a0, '
  f'N(g_b<1e-3)={np.sum((allgb>0)&(allgb<1e-3))}, N(g_b<1e-2)={np.sum((allgb>0)&(allgb<1e-2))}, N(g_b<=0)={np.sum(allgb<=0)}')
for th in [1e-2, 10**-1.8, 10**-1.6]:
    P(f'   selection v28 : N(g_b<{th:.3e})={np.sum(gb<th)}')

# --- seuil de w ou la loi commence a bouger aux g_b de SPARC
for lab, w in hyp:
    P(f'   {lab:>15s} : w={w:.3e}, g_b*(1%)~29.9 w^2 = {29.9*w*w:.3e} a0 (min SPARC retenu {gb.min():.3e})')

# --- borne sur w a partir des points les plus faibles disponibles
for th in [10**-2.0, 10**-1.8, 10**-1.6]:
    m3 = gb < th
    rbar = res[m3].mean(); sig = res[m3].std(ddof=1)/np.sqrt(m3.sum())
    # erreur par galaxie (les points d'une galaxie sont correles) : moyenne des moyennes par galaxie
    gals = sorted(set(names[m3])); rg = np.array([res[m3 & (names == g)].mean() for g in gals])
    sigg = rg.std(ddof=1)/np.sqrt(len(rg))
    def Dfun(w): return np.interp(np.log10(gb[m3]), LG, devgrid(w)).mean()
    P(f'\nseuil g_b<{th:.3e} a0 : N={m3.sum()}, Ngal={len(gals)}, residu moyen {rbar:+.4f}, sigma(points) {sig:.4f}, '
      f'moyenne des galaxies {rg.mean():+.4f} +- {sigg:.4f}')
    for w in [3e-3, 1e-2, 1.5e-2, 2e-2, 3e-2, 5e-2]:
        P(f'   w={w:.1e} : deviation moyenne predite {Dfun(w):+.4f} dex')
    for lab, target in [('D = r - 2 sigma_gal', rbar - 2*sigg), ('D = -2 sigma_gal (r:=0)', -2*sigg), ('D = -0.05 dex', -0.05)]:
        try:
            wl = brentq(lambda w: Dfun(w) - target, 1e-3, 0.3, xtol=1e-7)
            P(f'   {lab:26s}: w_max = {wl:.4e}  (f=1 -> v = {wl*c_kms:.0f} km/s ; f=1/3 -> {3*wl*c_kms:.0f} km/s)')
        except Exception as e:
            P(f'   {lab}: pas de solution ({e})')
open(OUT, 'w').write('\n'.join(lines) + '\n')
