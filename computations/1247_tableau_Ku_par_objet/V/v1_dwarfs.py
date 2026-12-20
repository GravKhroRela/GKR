"""1247 / V - v1: isolated dwarfs. Hardy threshold of the pole u = 0, object by object.

For each object: k_crit = K_crit/K_u,v27 (polarisable iff k < k_crit, constant K) ; V_inf,sp = V1 sqrt(k_crit) ;
f_crit for the candidate K(r) = f * K_eff(q(r)) (candidate itself is f = 1: polarisable iff f_crit > 1) ;
decisive radius (gain-weighted mean of the critical mode) and q/a0 there.

A. Read et al. 2019 dIrr (charge = Read's inferred profile, construction 1103/1237, edge 12.55 rhobar) ; check vs 1237.
B. Local-Group isolated dwarfs (depot isolated_855.csv = LVDB ; Leo A, Aquarius, SagDIG stellar values re-checked online
   in Kirby et al. 2017 ; Leo T in Vaz et al. 2023): POLARISED hypothesis = law charge of the baryons (stars Plummer a = r_h,
   gas sph. exponential, half-mass 2 r_h, M_gas = 1.33 M_HI). Variants: gas half-mass 1 and 3 r_h ; cored isothermal
   (r_c = 0.3 kpc ~ sqrt(kappa)) at the law V_f.
C. SPARC lowest thresholds (1103 list): UGC 7577, CamB, D564-8, UGC 4483 (charge = (Vobs^2 - Vbar^2) r/G, 1102 construction),
   plus their law residual (law prediction vs observed V at the last points).
D. Law-charge threshold as a function of M_b (the curve k_max(M_b) that a polarised isolated dwarf imposes).
Run: python3 -I v1_dwarfs.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1247/V')
from lib1247 import *
import csv
import prof
import sparc

out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

P('# K_u,v27 = 4e29 J/m ; V1 = V_inf(k=1) = %.3f km/s ; L = sqrt(K_u,v27/eps_L) = %.4f kpc (protocol 0.873) ; kappa = 0.1 kpc^2'
  % (V1, L_V27))
P('# columns: k_crit (const K) | V_sp | f_crit candidate (polarisable under the candidate iff f_crit > 1) |'
  ' r_dec (gain-weighted mode radius, kpc) | q/a0 at r_dec | q_max/a0 near | K_eff/K_v27 at q(r_dec)')
HDR = '%-12s %-26s %8s %7s %8s %7s %8s %8s %8s'
FMT = '%-12s %-26s %8.3f %7.2f %8.3f %7.2f %8.4f %8.4f %8.3f'
rows_all = []

def show(name, model, o):
    a = analyse(o)
    P(FMT % (name, model, a['k_crit'], a['V_sp'], a['f_crit'], a['r_mean_const'], a['q_mean_const'],
             a['q_max_const'], keff(a['q_mean_const'] * A0)))
    a.update(name=name, model=model)
    rows_all.append(a)
    return a

# ---------------- A ----------------
P('\n=== A. Read et al. 2019 dwarf irregulars (Read profile, edge 12.55 rhobar) ; 1237 V_sp in brackets ===')
P(HDR % ('name', 'model', 'k_crit', 'V_sp', 'f_cand', 'r_dec', 'q_dec/a0', 'qmax/a0', 'Keff(q)'))
ref1237 = dict(WLM=24.41, DDO52=27.26, DDO87=25.87, DDO154=28.26, Aquarius=10.79, NGC2366=31.66, CVnIdwA=14.36, DDO168=31.98)
for d in prof.read_table():
    if d['type'] != 'dIrr':
        continue
    p = prof.profile(d, 'read')
    R = prof.edge_R(p)
    o = prof.make_obj(p, R, 500)
    a = show(d['name'], 'Read2019 (1237: %.2f)' % ref1237[d['name']], o)

# ---------------- B ----------------
P('\n=== B. Local-Group isolated dwarfs, POLARISED hypothesis (law charge of the baryons) ===')
P('  data: depot isolated_855.csv (LVDB, logM* with M/L_V = 2, logMHI, r_h, sigma) ; overrides verified online:')
P('  Leo A, Aquarius, SagDIG: Kirby+2017 Table 4 (M* = 3.3e6/1.5e6/1.8e6, M_HI = 7.4e6/2.2e6/8.3e6, r_h = 517/312/277 pc);')
P('  Leo T: Vaz+2023 (M_HI = 4.1e5, M* ~ M_HI/2, r_h(3D) = 152 pc, sigma = 7.07 (+1.29,-1.12), D = 409 kpc)')
over = {'LeoA': (3.3e6, 7.4e6, 0.517), 'Aquarius': (1.5e6, 2.2e6, 0.312), 'SagDIG': (1.8e6, 8.3e6, 0.277),
        'LeoT': (2.05e5, 4.1e5, 0.152)}
L855 = list(csv.DictReader(l for l in open('/home/claude/depot_gkr/data/astro/isolated_855.csv') if not l.startswith('#')))
P(HDR % ('name', 'model', 'k_crit', 'V_sp', 'f_cand', 'r_dec', 'q_dec/a0', 'qmax/a0', 'Keff(q)'))
lg = {}
for t in L855:
    nm = t['nom']
    if nm in over:
        Ms, MHI, rh = over[nm]
    else:
        Ms = 10**float(t['logMs']); MHI = 10**float(t['logMHI']) if t['logMHI'] else 0.0; rh = float(t['rh']) / 1e3
    Mg = 1.33 * MHI
    res = []
    for fg in (2.0, 1.0, 3.0):
        o = law_charge_obj(Ms, rh, max(Mg, 1.0), fgas=fg, name=nm)
        a = show(nm, 'law, gas %.0f r_h, Mb=%.2e' % (fg, Ms + Mg), o)
        res.append(a)
    Vf = (G * (Ms + Mg) * A0)**0.25
    o = iso_obj(Vf, 0.3, edge_iso(Vf), name=nm)
    a = show(nm, 'iso V_f=%.1f r_c=0.3' % Vf, o)
    res.append(a)
    lg[nm] = dict(Mb=Ms + Mg, Vf=Vf, kc=[r['k_crit'] for r in res], fc=[r['f_crit'] for r in res],
                  q=[r['q_mean_const'] for r in res], sig=float(t['sig']))
P('\n  summary B (law hypothesis): name, M_b, V_f(law), k_crit range, f_cand range, q_dec range, sigma_obs (LVDB)')
for nm, d in lg.items():
    P('  %-12s M_b=%.2e V_f=%5.1f  k_crit = %.3f-%.3f  (V_sp %.1f-%.1f)  f_cand = %.3f-%.3f  q_dec/a0 = %.3f-%.3f  sigma=%.1f'
      % (nm, d['Mb'], d['Vf'], min(d['kc']), max(d['kc']), V_of_k(min(d['kc'])), V_of_k(max(d['kc'])),
         min(d['fc']), max(d['fc']), min(d['q']), max(d['q']), d['sig']))

# ---------------- C ----------------
P('\n=== C. SPARC: lowest Hardy thresholds (1103 list), observed charge, relaxed penalty ===')
T, names = sparc.galaxies(2)
P(HDR % ('name', 'model', 'k_crit', 'V_sp', 'f_cand', 'r_dec', 'q_dec/a0', 'qmax/a0', 'Keff(q)'))
for nm in ('UGC07577', 'CamB', 'D564-8', 'UGC04483', 'UGC07559', 'UGC07866'):
    o = sparc.make(nm, T[nm], mode='obs', relaxed=True)
    show(nm, 'SPARC obs (Vf=%.1f)' % o.Vf, o)
    d = sparc.rotmod(nm)
    rr, Vo, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    Vbar2 = Vg * np.abs(Vg) + 0.5 * Vd * np.abs(Vd) + 0.7 * Vb * np.abs(Vb)
    gN = np.maximum(Vbar2, 1e-9) / rr
    Vlaw = np.sqrt(rr * (gN + core.law_q(gN)))
    res = np.log10(Vo[-3:] / Vlaw[-3:])
    pull = (Vo[-3:] - Vlaw[-3:]) / eV[-3:]
    P('      law check (Y*=0.5): last 3 points r = %s kpc ; Vobs = %s ; Vlaw = %s ; log(Vobs/Vlaw) = %s ; pulls = %s'
      % (np.round(rr[-3:], 2), np.round(Vo[-3:], 1), np.round(Vlaw[-3:], 1), np.round(res, 3), np.round(pull, 1)))
    r_all = np.log10(Vo / Vlaw)
    P('      all points: median log(Vobs/Vlaw) = %+.3f, rms = %.3f, n = %d ; distance %s' % (np.median(r_all), np.sqrt(np.mean(r_all**2)), len(rr), 'see SPARC table'))

# ---------------- D ----------------
P('\n=== D. law-charge threshold vs baryonic mass (stars = gas/1, r_h from M* ~ (r_h/0.3 kpc)^... fixed r_h grid) ===')
P('  k_max(M_b): an isolated dwarf of baryonic mass M_b that follows the law is polarisable only if k < k_crit.')
P('  M_b       V_f(law)   r_h=0.15   r_h=0.3   r_h=0.6 kpc  (k_crit, gas = stars, gas half-mass 2 r_h)')
for Mb in (3e5, 1e6, 3e6, 1e7, 3e7, 1e8, 1e9):
    Vf = (G * Mb * A0)**0.25
    ks = []
    for rh in (0.15, 0.3, 0.6):
        o = law_charge_obj(Mb / 2, rh, Mb / 2, fgas=2.0)
        ks.append(analyse(o)['k_crit'])
    P('  %.1e  %6.2f    %7.3f   %7.3f   %7.3f      (k_crit/(V_f/V1)^2 = %.2f-%.2f)'
      % (Mb, Vf, ks[0], ks[1], ks[2], min(ks) / k_of_V(Vf), max(ks) / k_of_V(Vf)))

np.save('/home/claude/gkr/dossier_1247/V/v1_rows.npy', rows_all, allow_pickle=True)
open('/home/claude/gkr/dossier_1247/V/v1_dwarfs_out.txt', 'w').write('\n'.join(out) + '\n')
