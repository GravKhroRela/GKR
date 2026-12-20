"""1269 / V -- Q2 : champ lentille predit de 0,1 a 1,5 Mpc et inventaire de la charge.
Modeles (baryons ponctuels M_b, LIBRE dans chaque ajustement ; seule la forme est testee) :
  M0 : loi sans bord (reference).
  A  : loi jusqu'a r_f (charge condensee), puis enveloppe normale isotherme sigma = V_f/sqrt2
       (sphere isotherme : M croit comme V_f^2 r/G), jusqu'au rayon de rebroussement r_ta = (2 sqrt2/pi) V_f t0,
       puis plus rien (Newton).
  B  : loi jusqu'a r_f, puis rien (Kepler).
  C  : loi jusqu'a r_f, puis queue de poussiere rho ~ r^-3 continue en r_f.
r_f = frontiere de coherence (D = 2,612, s = V_f/sqrt2), regime profond, a 2,5 et 3 eV ; variante 'chaleur au
coeur' s = 1,708 V_f (1265).
Donnees : Brouwer et al. 2021 (Fig. 3, covariance complete), Mistele et al. 2024 (V_c, erreurs diagonales).
Inventaire : charge requise dans R, comparee a f_c [M_NFW(<R) + (4pi/3) R^3 rho_m] (Moster 2013, Dutton-Maccio
2014, de memoire) et densite cosmique de charge (fonction de masse stellaire de Baldry et al. 2012, verifiee).
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1269/V')
import numpy as np
from scipy.optimize import minimize_scalar
from lib1269 import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = '/home/claude/gkr/dossier_1269/V/v2_lentilles_out.txt'
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

T0 = 13.8
EM = ESDModel()
rr = EM.r


def Mc_model(Mb, mode, m_ev, heat=False):
    vf = Vf(Mb)
    q, rho, Mc, Vc = law_point(Mb, rr)
    if mode == 'M0':
        return Mc
    s = 1.708 * vf if heat else vf / np.sqrt(2)
    rf = r_front_deep(vf, m_ev, s)
    rta = 2 * np.sqrt(2) / np.pi * vf * KMS_KPC_GYR * T0
    Mf = np.interp(rf, rr, Mc)
    o = rr > rf
    M = Mc.copy()
    if mode == 'A':
        M[o] = Mf + vf ** 2 * (np.minimum(rr[o], max(rta, rf)) - rf) / G
    elif mode == 'B':
        M[o] = Mf
    elif mode == 'C':
        rho_f = np.interp(rf, rr, rho)
        M[o] = Mf + 4 * np.pi * rho_f * rf ** 3 * np.log(rr[o] / rf)
    return M


def vmodel(R, Mb, mode, m_ev, heat=False):
    M = Mc_model(Mb, mode, m_ev, heat)
    return np.sqrt(G * (Mb + np.interp(R, rr, M)) / R)


# ------------------------------------------------ Brouwer
R, esd, err, C, mins = load_brouwer_fig3()
n = len(R)
sel = R <= 1500
P(f'Brouwer 2021 Fig. 3 : {n} rayons ({R[0]:.0f}-{R[-1]:.0f} kpc), 4 tranches de masse stellaire ; ajustement sur R <= 1,5 Mpc ({sel.sum()} points/tranche)')
idx = np.concatenate([np.where(sel)[0] + b * n for b in range(4)])
Cs = C[np.ix_(idx, idx)]
Ci = np.linalg.inv(Cs)
# fit per bin separately using the block (bins correlated weakly; we fit each bin with its own block, then total with full)
results = {}
models = [('M0', None, False), ('A', 2.5, False), ('A', 3.0, False), ('B', 2.5, False), ('B', 3.0, False),
          ('C', 3.0, False), ('A', 3.0, True), ('B', 3.0, True)]


def esd_bin(b, Mb, mode, m_ev, heat):
    return EM.esd(R[sel], Mb, lambda r: np.interp(r, rr, Mc_model(Mb, mode, m_ev, heat)))


P('\nChi2 Brouwer (covariance complete, M_b libre par tranche) :')
P('  modele          chi2_tot (N=%d)   log Mb par tranche' % (4 * sel.sum()))
best = {}
for mode, m_ev, heat in models:
    lMs = []
    preds = []
    for b in range(4):
        blk = slice(b * sel.sum(), (b + 1) * sel.sum())
        Cb = np.linalg.inv(Cs[blk, blk])
        d = esd[b][sel]
        f = lambda lM: (lambda r_: r_ @ Cb @ r_)(d - esd_bin(b, 10 ** lM, mode, m_ev, heat))
        res = minimize_scalar(f, bounds=(9.0, 12.0), method='bounded', options=dict(xatol=2e-3))
        lMs.append(res.x)
        preds.append(esd_bin(b, 10 ** res.x, mode, m_ev, heat))
    pv = np.concatenate(preds); dv = np.concatenate([esd[b][sel] for b in range(4)])
    chi = (dv - pv) @ Ci @ (dv - pv)
    lab = f'{mode}' + (f' {m_ev} eV' if m_ev else '') + (' chaud' if heat else '')
    best[lab] = (chi, lMs, preds)
    P(f'  {lab:16s} {chi:8.1f}          ' + ' '.join(f'{x:.2f}' for x in lMs))
c0 = best['M0'][0]
P('  Delta chi2 / M0 : ' + ' ; '.join(f'{k}: {v[0]-c0:+.1f}' for k, v in best.items() if k != 'M0'))
for lab in ('A 3.0 eV', 'B 3.0 eV'):
    P(f'  {lab} : r_f par tranche (kpc) = ' + ' '.join(f'{r_front_deep(Vf(10**x), 3.0):.0f}' for x in best[lab][1]) +
      ' ; r_ta = ' + ' '.join(f'{2*np.sqrt(2)/np.pi*Vf(10**x)*KMS_KPC_GYR*T0:.0f}' for x in best[lab][1]))

# ------------------------------------------------ Mistele
rows = load_mistele()
P('\nMistele 2024 (echantillon All, erreurs stat+syst diagonales, 30 kpc <= R <= 1,5 Mpc) :')
mis = {}
for b in (1, 2, 3, 4):
    Rm, Vm, es, ey = mistele_bin(rows, 'All', b)
    e = np.hypot(es, ey)
    m = (Rm <= 1500) & (Rm >= 30)
    mis[b] = (Rm[m], Vm[m], e[m])
P('  tranche  lMb,eff  ' + '  '.join(f'{lab:>12s}' for lab, _, _ in [('M0',0,0),('A3',0,0),('B3',0,0),('A2.5',0,0),('B3ch',0,0),('A3ch',0,0)]))
tot = {}
for b in (1, 2, 3, 4):
    Rm, Vm, e = mis[b]
    line = []
    for lab, mode, m_ev, heat in [('M0', 'M0', 3.0, False), ('A3', 'A', 3.0, False), ('B3', 'B', 3.0, False),
                                  ('A2.5', 'A', 2.5, False), ('B3ch', 'B', 3.0, True), ('A3ch', 'A', 3.0, True)]:
        f = lambda lM: np.sum(((Vm - vmodel(Rm, 10 ** lM, mode, m_ev, heat)) / e) ** 2)
        r_ = minimize_scalar(f, bounds=(9.0, 12.5), method='bounded', options=dict(xatol=1e-3))
        tot[lab] = tot.get(lab, 0) + r_.fun
        line.append(f'{r_.fun:6.1f}({r_.x:.2f})')
    P(f'  {b}       {MB_EFF["All"][b-1]:.2f}   ' + ' '.join(line))
P('  total : ' + ' ; '.join(f'{k} {v:.1f}' for k, v in tot.items()) + f'  (N = {sum(len(mis[b][0]) for b in mis)})')
# with published Mb,eff fixed : V_obs/V_model at 300, 600, 1000 kpc
P('  M_b fixe (M_b,eff publie) : <V_obs/V_modele> sur 300-1000 kpc :')
for b in (1, 2, 3, 4):
    Rm, Vm, e = mis[b]
    Mb = 10 ** MB_EFF['All'][b - 1]
    w = (Rm >= 300) & (Rm <= 1000)
    P(f'    tranche {b} (V_f = {Vf(Mb):.0f} km/s) : M0 {np.average(Vm[w]/vmodel(Rm[w],Mb,"M0",3), weights=1/e[w]**2):.2f} ; '
      f'A 3 eV {np.average(Vm[w]/vmodel(Rm[w],Mb,"A",3), weights=1/e[w]**2):.2f} ; B 3 eV {np.average(Vm[w]/vmodel(Rm[w],Mb,"B",3), weights=1/e[w]**2):.2f} ; '
      f'B 3 eV chaud {np.average(Vm[w]/vmodel(Rm[w],Mb,"B",3,True), weights=1/e[w]**2):.2f}')

# ------------------------------------------------ inventaire par galaxie
P('\nInventaire : charge requise M_req(<R) = V_f^2 R/G - (3/8) M_b (loi + enveloppe isotherme)')
P('  disponible = f_c [M_NFW(<R) + (4pi/3) R^3 rho_m], f_c = Omega_c/Omega_m ; M200 par Moster 2013 avec M* = M_b/1,4 (de memoire)')
P('   Mb      Vf    r_f(3eV) M_c(<r_f)   M200    | rapport requis/disponible  R = 0,3   0,6   1,0   1,5 Mpc')
for Mb in (1e9, 1e10, 6e10, 1e11, 2e11):
    vf = Vf(Mb); rf = r_front_deep(vf, 3.0)
    Ms = Mb / 1.4
    M2 = M200_of_Mstar(Ms)
    rat = []
    for Rk in (300, 600, 1000, 1500):
        req = vf ** 2 * Rk / G - 3 / 8 * Mb
        av = OC / OM * (nfw_M(M2, Rk) + 4 * np.pi / 3 * Rk ** 3 * OM * RHO_CRIT)
        rat.append(req / av)
    P(f'  {Mb:.0e}  {vf:5.0f}  {rf:6.0f}   {vf**2*rf/G:.2e}   {M2:.2e} |  ' + '  '.join(f'{x:5.2f}' for x in rat))

# ------------------------------------------------ inventaire cosmique
P('\nInventaire cosmique : sum_galaxies M_c(<r_f) contre Omega_c rho_crit (fonction de masse de Baldry et al. 2012, H0 = 70)')
lM = np.linspace(8.0, 11.5, 351)
Ms = 10 ** lM
phi = np.log(10) * np.exp(-Ms / 10 ** 10.66) * (3.96e-3 * (Ms / 10 ** 10.66) ** (1 - 0.35) +
                                              0.79e-3 * (Ms / 10 ** 10.66) ** (1 - 1.47))   # Mpc^-3 dex^-1
# gas: M_b = M* (1 + f_g), f_g ~ 10^(-0.5 (lM-9)) capped (de memoire, ordre de grandeur)
fg = np.clip(10 ** (-0.5 * (lM - 9.0)), 0.1, 10)
Mbg = Ms * (1 + fg)
rhoc_Mpc = OC * RHO_CRIT * 1e9
P(f'  rho_c cosmique = {rhoc_Mpc:.3g} Msun/Mpc^3 ; n(M* > 1e8) = {np.trapezoid(phi, lM):.3g} Mpc^-3')
for m_ev in (2.5, 3.0):
    vf = Vf(Mbg); rf = r_front_deep(vf, m_ev)
    Mreq = vf ** 2 * rf / G
    dens = np.trapezoid(phi * Mreq, lM)
    fill = np.trapezoid(phi * 4 * np.pi / 3 * (rf / 1e3) ** 3, lM)
    P(f'  m = {m_ev} eV : sum n M_c(<r_f) = {dens:.3g} Msun/Mpc^3 = {dens/rhoc_Mpc:.2f} rho_c ; '
      f'fraction de volume des domaines (sans recouvrement) = {fill:.2f}')
    for cut in (8, 9, 10):
        m_ = lM >= cut
        P(f'      contribution M* >= 1e{cut} : {np.trapezoid((phi*Mreq)[m_], lM[m_])/rhoc_Mpc:.2f} rho_c ; '
          f'volume {np.trapezoid((phi*4*np.pi/3*(rf/1e3)**3)[m_], lM[m_]):.2f}')
for Rk in (300, 1000):
    dens = np.trapezoid(phi * Vf(Mbg) ** 2 * Rk / G, lM)
    P(f'  charge a R = {Rk} kpc autour de chaque galaxie (loi + isotherme) : {dens/rhoc_Mpc:.2f} rho_c')

# ------------------------------------------------ figure
fig, axs = plt.subplots(2, 4, figsize=(15, 7))
labs = [('M0', 'k-', 'loi sans bord'), ('A 3.0 eV', 'C0-', 'A : loi→$r_f$ + isotherme (3 eV)'),
        ('B 3.0 eV', 'C3--', 'B : loi→$r_f$ puis Kepler (3 eV)'), ('B 3.0 eV chaud', 'C1:', 'B, chaleur au cœur')]
Rf = np.logspace(np.log10(30), np.log10(2600), 80)
for b in range(4):
    ax = axs[0, b]
    ax.errorbar(R, esd[b], yerr=err[b], fmt='o', color='0.3', ms=3)
    for lab, st, ll in labs:
        mode, m_ev, heat = {'M0': ('M0', 3.0, False), 'A 3.0 eV': ('A', 3.0, False), 'B 3.0 eV': ('B', 3.0, False),
                            'B 3.0 eV chaud': ('B', 3.0, True)}[lab]
        Mb = 10 ** best[lab][1][b]
        ax.plot(Rf, EM.esd(Rf, Mb, lambda r: np.interp(r, rr, Mc_model(Mb, mode, m_ev, heat))), st, label=ll)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_ylim(0.1, 200); ax.axvline(1500, color='0.8', lw=0.8)
    ax.set_title(f'Brouwer 2021, tranche {b+1}', fontsize=9); ax.set_xlabel('R [kpc]')
    if b == 0:
        ax.set_ylabel('$\\Delta\\Sigma$ [M$_\\odot$ pc$^{-2}$]'); ax.legend(fontsize=6)
for b in range(4):
    ax = axs[1, b]
    Rm, Vm, es, ey = mistele_bin(rows, 'All', b + 1)
    ax.errorbar(Rm, Vm, yerr=np.hypot(es, ey), fmt='o', color='0.3', ms=3)
    Mb = 10 ** MB_EFF['All'][b]
    for lab, mode, m_ev, heat, st in [('loi sans bord', 'M0', 3, False, 'k-'), ('A (3 eV)', 'A', 3.0, False, 'C0-'),
                                     ('A (2,5 eV)', 'A', 2.5, False, 'C2-.'), ('B (3 eV)', 'B', 3.0, False, 'C3--'),
                                     ('B chaud (3 eV)', 'B', 3.0, True, 'C1:')]:
        ax.plot(Rf, vmodel(Rf, Mb, mode, m_ev, heat), st, label=lab)
    ax.set_xscale('log'); ax.set_ylim(0, 400); ax.axvline(1500, color='0.8', lw=0.8)
    ax.set_title(f'Mistele 2024, log M$_b$ = {MB_EFF["All"][b]}', fontsize=9); ax.set_xlabel('R [kpc]')
    if b == 0:
        ax.set_ylabel('$V_c$ [km/s]'); ax.legend(fontsize=6)
plt.tight_layout(); plt.savefig('/home/claude/gkr/dossier_1269/V/fig_lentilles.png', dpi=120)
open(OUT, 'w').write('\n'.join(out) + '\n')
