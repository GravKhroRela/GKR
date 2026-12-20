"""1269 / V -- Q1 : SPARC a mc^2 = 2,5 et 3 eV.
(a) RAR : biais et dispersion de la loi (selection de la confrontation : Q<=2, i>=30, err V <10 %, g_b>0).
(b) Domaine condense : D_loi >= 2,612 en chaque point (s = V_obs/sqrt2) ; frontiere r_f de chaque galaxie
    (s = V_f/sqrt2 ; variante chaleur gardee au coeur : s = 1,708 V_f, cf. 1265) comparee au dernier point.
(c) Tully-Fisher baryonique : normalisation asymptotique 1/(G a0), lecture au dernier point avec 5/8.
(d) Membres du groupe de la Grande Ourse (f_D = 4) contre les autres : residus de la RAR.
Figure : fig_rar.png.
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1269/V')
import numpy as np
from lib1269 import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = '/home/claude/gkr/dossier_1269/V/v1_sparc_out.txt'
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

UD, UB = 0.5, 0.7
tab = sparc_table()
P(f'SPARC : {len(tab)} galaxies dans la table')
P(f'controle loi : x_law(1e-3) = {x_law(1e-3)[0]:.5f} (1136 : 0,03125) ; x_law(1) = {x_law(1.0)[0]:.4f} (0,6715)')

rows = []
gal = {}
for name, info in tab.items():
    d = sparc_curve(name)
    r, vobs, ev, vg, vd, vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    v2b = vg * np.abs(vg) + UD * vd * np.abs(vd) + UB * vb * np.abs(vb)
    gb = v2b / r
    gobs = vobs ** 2 / r
    gal[name] = dict(r=r, vobs=vobs, ev=ev, gb=gb, gobs=gobs, **info)

# (a) RAR
sel_g = [n for n, g in gal.items() if g['Q'] <= 2 and g['inc'] >= 30]
GB, GO, NM = [], [], []
for n in sel_g:
    g = gal[n]
    m = (g['gb'] > 0) & (g['ev'] / np.maximum(g['vobs'], 1e-9) < 0.10) & (g['vobs'] > 0)
    GB += list(g['gb'][m]); GO += list(g['gobs'][m]); NM += [n] * int(m.sum())
GB, GO, NM = np.array(GB), np.array(GO), np.array(NM)
res = np.log10(GO) - np.log10(g_law(GB))
res_s = np.log10(GO) - np.log10(g_simple(GB))
P(f'\n(a) RAR : {len(GB)} points, {len(set(NM))} galaxies')
P(f'    loi : biais {res.mean():+.3f} dex, dispersion {res.std():.3f} dex ; fonction simple : {res_s.mean():+.3f}, {res_s.std():.3f}')
P(f'    ecart max loi/simple sur 1e-3..1e2 a0 : '
  f'{np.max(np.abs(g_law(np.logspace(-3,2,400)*A0)/g_simple(np.logspace(-3,2,400)*A0)-1))*100:.2f} %')
# per galaxy mean residual (galaxy-to-galaxy scatter)
mg = np.array([res[NM == n].mean() for n in sorted(set(NM))])
P(f'    residu moyen par galaxie : dispersion {mg.std():.3f} dex')

# (b) domaine condense
P('\n(b) Domaine condense')
for m_ev in (2.5, 3.0, 3.5, 4.0):
    Dp = []
    for n in sel_g:
        g = gal[n]
        ok = (g['gb'] > 0) & (g['vobs'] > 0)
        r = g['r'][ok]
        if len(r) < 3:
            continue
        q = A0 * x_law(g['gb'][ok] / A0)
        lnq = np.log(q)
        s = np.gradient(lnq, np.log(r))
        rho = q / (4 * np.pi * G * r) * (2 + s)
        good = rho > 0
        Dp += list(degeneracy(rho[good], g['vobs'][ok][good] / np.sqrt(2), m_ev))
    Dp = np.array(Dp)
    P(f'    m = {m_ev} eV : points avec D_loi < 2,612 : {np.mean(Dp < ZETA32):.4f} ; D min = {Dp.min():.1f} ; '
      f'D median = {np.median(Dp):.3g}')

# r_f per galaxy vs last point
P('    frontiere r_f (s = V_f/sqrt2) et variante chaleur au coeur (s = 1,708 V_f) contre dernier point R_last :')
rlast, Vfl, Mbl, names_b = [], [], [], []
for n in tab:
    g = gal[n]
    Mb = 0.5 * g['L36'] * 1e9 + 1.33 * g['MHI'] * 1e9
    vf = g['Vflat'] if g['Vflat'] > 0 else np.nanmax(g['vobs'][-3:])
    rlast.append(g['r'][-1]); Vfl.append(vf); Mbl.append(Mb); names_b.append(n)
rlast, Vfl, Mbl = map(np.array, (rlast, Vfl, Mbl))
for m_ev in (2.5, 3.0):
    rf = r_front_deep(Vfl, m_ev)
    rfh = r_front_deep(Vfl, m_ev, s_kms=1.708 * Vfl)
    P(f'    m = {m_ev} eV : r_f = {np.min(rf):.0f}-{np.max(rf):.0f} kpc (mediane {np.median(rf):.0f}) ; '
      f'min r_f/R_last = {np.min(rf/rlast):.1f} ; chaleur au coeur : r_f = {np.min(rfh):.0f}-{np.max(rfh):.0f} kpc, '
      f'min r_f/R_last = {np.min(rfh/rlast):.2f}, galaxies avec R_last > r_f : {int(np.sum(rlast > rfh))}')
P(f'    R_last SPARC : max {rlast.max():.0f} kpc ({names_b[int(np.argmax(rlast))]})')
P(f'    controle exact/profond (Mb=1e10, 3 eV) : r_f exact {r_front(1e10, 3.0):.0f} kpc, profond {r_front_deep(Vf(1e10), 3.0):.0f} kpc')

# (c) BTFR
P('\n(c) Tully-Fisher baryonique (Q<=2, i>=30, V_flat>0, e_Vf/Vf<0,1)')
selb = np.array([tab[n]['Q'] <= 2 and tab[n]['inc'] >= 30 and tab[n]['Vflat'] > 0 and
                 tab[n]['eVflat'] / tab[n]['Vflat'] < 0.1 for n in names_b])
lM, lV = np.log10(Mbl[selb]), np.log10(Vfl[selb])
A = np.polyfit(lV, lM, 1)
P(f'    N = {selb.sum()} ; ajustement direct log Mb = {A[0]:.2f} log Vf + {A[1]:.2f} ; dispersion {np.std(lM - np.polyval(A, lV)):.3f} dex')
norm_obs = np.median(10 ** (lM - 4 * lV))
P(f'    Mb/Vf^4 median (pente 4) : {norm_obs:.1f} Msun km^-4 s^4 ; dispersion de log(Mb/Vf^4) : {np.std(lM-4*lV):.3f} dex')
P(f'    asymptotique 1/(G a0) = {1/(G*A0):.1f}')
rM = np.sqrt(G * Mbl[selb] / A0)
xr = rlast[selb] / rM
fac = (1 + 5 * rM / (8 * rlast[selb])) ** 2
P(f'    R_last/r_M : mediane {np.median(xr):.2f} (5-95 % : {np.percentile(xr,5):.2f}-{np.percentile(xr,95):.2f})')
P(f'    loi lue au dernier point : Mb/V^4 = 1/(G a0 (1+5 r_M/8R)^2), mediane {np.median(1/(G*A0)/fac):.1f} ; '
  f'dispersion predite (lecture seule) {np.std(np.log10(fac)):.3f} dex')
# exact law at the last point for a point mass (check of 5/8)
for X in (2.0, 3.7, 6.0):
    Mb = 1e10; rM0 = np.sqrt(G * Mb / A0); r = X * rM0
    q, rho, Mc, Vc = law_point(Mb, np.array([r]))
    P(f'    controle 5/8 (point, r = {X} r_M) : V^4 exact/Vf^4 = {(Vc[0]/Vf(Mb))**4:.4f} ; (1+5/8X)^2 = {(1+5/(8*X))**2:.4f}')

# (d) Grande Ourse
P('\n(d) Groupe de la Grande Ourse (f_D = 4) : residus de la RAR')
uma = np.array([tab[n]['fD'] == 4 for n in NM])
ug = sorted(set(NM[uma]))
P(f'    {len(ug)} galaxies, {uma.sum()} points : biais {res[uma].mean():+.3f}, dispersion {res[uma].std():.3f} ; '
  f'autres : biais {res[~uma].mean():+.3f}, dispersion {res[~uma].std():.3f}')
deep = GB < 0.3 * A0
P(f'    regime profond (g_b < 0,3 a0) : UMa biais {res[uma & deep].mean():+.3f} (N={np.sum(uma&deep)}), '
  f'autres {res[~uma & deep].mean():+.3f} (N={np.sum(~uma&deep)})')
mgu = np.array([res[NM == n].mean() for n in ug])
mgo = np.array([res[NM == n].mean() for n in sorted(set(NM[~uma]))])
from scipy.stats import ks_2samp, ttest_ind
P(f'    residus moyens par galaxie : UMa {mgu.mean():+.3f} +/- {mgu.std()/np.sqrt(len(mgu)):.3f}, autres {mgo.mean():+.3f} +/- {mgo.std()/np.sqrt(len(mgo)):.3f} ; '
  f'KS p = {ks_2samp(mgu, mgo).pvalue:.2f}')
# what if UMa members had no support: dust halo -> field newtonian+inherited; illustrate: required ratio
P('    (un membre non soutenu garderait g_obs = g_b + champ de sa poussiere : aucune raison de suivre la loi a 0,1 dex)')

# figure
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw=dict(width_ratios=[1.3, 1]))
x = np.log10(GB / A0 * A0_SI); yv = np.log10(GO / A0 * A0_SI)
ax[0].plot(x, yv, '.', ms=2, color='0.65', label=f'SPARC ({len(GB)} points, {len(set(NM))} galaxies)')
xx = np.logspace(-13, -8, 300)
ax[0].plot(np.log10(xx), np.log10(g_law(xx / A0_SI * A0) / A0 * A0_SI), 'k-', lw=2, label='loi des rotors ($a_0=1{,}132\\times10^{-10}$)')
ax[0].plot(np.log10(xx), np.log10(xx), 'k:', label='$g=g_b$')
bins = np.arange(-12.4, -8.6, 0.2)
for i in range(len(bins) - 1):
    m = (x >= bins[i]) & (x < bins[i + 1])
    if m.sum() > 10:
        ax[0].errorbar(x[m].mean(), yv[m].mean(), yerr=yv[m].std(), fmt='s', color='C3', ms=4)
ax[0].plot(x[uma], yv[uma], '.', ms=2, color='C0', label='Grande Ourse (f_D = 4)')
ax[0].set_xlabel('$\\log_{10}\\, g_b$ [m s$^{-2}$]'); ax[0].set_ylabel('$\\log_{10}\\, g_{\\rm obs}$ [m s$^{-2}$]')
ax[0].legend(fontsize=7, loc='upper left'); ax[0].set_title('Relation d\'accélération radiale')
ax[1].plot(x, res, '.', ms=2, color='0.65')
for i in range(len(bins) - 1):
    m = (x >= bins[i]) & (x < bins[i + 1])
    if m.sum() > 10:
        ax[1].errorbar(x[m].mean(), res[m].mean(), yerr=res[m].std(), fmt='s', color='C3', ms=4)
ax[1].axhline(0, color='k')
ax[1].set_ylim(-0.6, 0.6); ax[1].set_xlabel('$\\log_{10}\\, g_b$ [m s$^{-2}$]'); ax[1].set_ylabel('résidu [dex]')
ax[1].set_title(f'biais {res.mean():+.3f} dex, dispersion {res.std():.2f} dex')
plt.tight_layout(); plt.savefig('/home/claude/gkr/dossier_1269/V/fig_rar.png', dpi=130)
open(OUT, 'w').write('\n'.join(out) + '\n')
