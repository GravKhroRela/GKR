"""1237 / V - Q1: the data behind the dwarf sorting (Read, Walker & Steger 2019, MNRAS 484, 1401, Table 1).

Part A. For each of the 16 dwarfs: charge profile = Read's inferred non-baryonic profile (generalised NFW fitted to rho(150 pc), gamma(150 pc)
        and pre-infall M200, construction of 1103/V), edge (Jacobi radius at pericentre in a 200 km/s host for the dSphs ;
        rho = 12.55 rhobar for the dIrrs), velocity, sizes, central/mean density, field q, density / birth density,
        and the Hardy threshold V_inf,sp (1103/V construction, recomputed).
Part B. Law test: is the measured rho(150 pc) compatible with a POLARISED dwarf (lam = 1 law charge, no cohesion)
        or with a DUST dwarf (inherited NFW halo, Dutton-Maccio concentration, Read's M200)?
        Baryons: stars Plummer (a = R_1/2), gas spherical exponential with half-mass radius f R_1/2, f = 1, 2, 3.
Part C. Isolated Local-Group dwarfs of 855 (LVDB sigma): law sigma (exact virial, Plummer a = r_h, isolated) vs observed.
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1237/V')
from lib1237 import *
import csv
from prof import read_table, profile, jacobi_R, edge_R, make_obj, rows, DATA
from core import RHOBAR as RHOBAR_1102

out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

T = {t['name']: t for t in rows(DATA + 'read2019_table1.csv')}
P('# constants: PI0 = %.4e Msun(km/s)^2/kpc^3 ; rho_nais = PI0/sig*^2 = %.1f Msun/kpc^3 ; rhobar(1102) = %.2f ; '
  'rhobar(PI0/25.1 sig*^2) = %.2f ; K1 = %.4e ; V_inf(v27 K_u) = %.2f km/s ; ell = %.0f kpc'
  % (PI0, RHO_NAIS, RHOBAR_1102, RHOBAR_C, K1, vinf_of_K(KU), ELL0))

# ---------------- Part A ----------------
P('\n## Part A: Read+2019 dwarfs as charge profiles')
P('name      type  M*+Mg[1e6]  M200[1e9]  R1/2  rs    R_edge  Vc(R1/2) Vmax  rho150[1e7] rho(30pc)[1e7] <rho>_R1/2[1e7]  '
  '<rho>_edge  q(R1/2)/a0  rho150/rho_nais  Vinf_sp')
A = []
for d in read_table():
    p = profile(d, 'read')
    R = jacobi_R(p, d['rp'], 200.0, 2.0) if d['type'] == 'dSph' else edge_R(p)
    t = T[d['name']]
    Mb = (float(t['Mstar']) + float(t['Mgas'])) * 1e6
    R12 = d['R12']
    Vc12 = np.sqrt(G * p.M(R12) / R12)
    rr = np.geomspace(1e-3, R, 2000)
    Vmax = np.sqrt(G * p.M(rr) / rr).max()
    rho12 = p.M(R12) / (4 / 3 * np.pi * R12**3)
    rhoR = p.M(R) / (4 / 3 * np.pi * R**3)
    q12 = G * p.M(R12) / R12**2
    Ks = make_obj(p, R, 500).K_spont()
    row = dict(name=d['name'], type=d['type'], Mb=Mb, M200=d['M200'], R12=R12, rs=p.rs, R=R, Vc12=Vc12, Vmax=Vmax,
               rho150=d['rho150'], rho30=p.rho(0.03), rho12=rho12, rhoR=rhoR, q12=q12 / A0,
               nais=d['rho150'] / RHO_NAIS, vsp=vinf_of_K(Ks), Ksp=Ks)
    A.append(row)
    P('%-9s %-4s %9.2f %9.2f %6.2f %5.2f %7.2f %7.1f %6.1f %8.2f %9.2f %10.2f %11.3g %9.3f %12.3g %7.2f'
      % (row['name'], row['type'], Mb / 1e6, d['M200'] / 1e9, R12, p.rs, R, Vc12, Vmax, d['rho150'] / 1e7,
         row['rho30'] / 1e7, rho12 / 1e7, rhoR, row['q12'], row['nais'], row['vsp']))
np.save('/home/claude/gkr/dossier_1237/V/v1_partA.npy', A, allow_pickle=True)

# ---------------- Part B: law test at 150 pc ----------------
P('\n## Part B: rho(150 pc) measured vs POLARISED (law, lam=1, kappa=0) vs DUST (NFW, c_DM14, Read M200)')
P('  law: stars Plummer a = R1/2 ; gas spherical exponential, half-mass radius f*R1/2 (f = 1/2/3) ; isolated, no EFE')
P('name      rho150 (-,+)[1e7]   law f=1   f=2   f=3   [1e7]  | NFW dust [1e7] (M200 -1sig, +1sig) | '
  'log(law_f2/obs)  log(NFW/obs)  pull_law(f=2)  pull_NFW')
r = np.geomspace(1e-3, 30, 6000)
B = []
for d in read_table():
    t = T[d['name']]
    Ms, Mg, R12 = float(t['Mstar']) * 1e6, float(t['Mgas']) * 1e6, d['R12']
    law = []
    for f in (1, 2, 3):
        hg = f * R12 / 2.674
        Mb_of_r = lambda x: plummer_M(x, Ms, R12) + (expsph_M(x, Mg, hg) if Mg > 0 else 0.0)
        q, Mc, rho = law_charge(r, Mb_of_r)
        law.append(np.interp(0.15, r, rho))
    nf = [NFW(m).rho(0.15) for m in (d['M200'], max(d['M200'] - d['M200e'], 0.1 * d['M200']), d['M200'] + d['M200e'])]
    obs, em, ep = d['rho150'], d['rem'], d['rep']
    def pull(x):
        return (x - obs) / (ep if x > obs else em)
    B.append(dict(name=d['name'], type=d['type'], obs=obs, law=law, nfw=nf, pl=pull(law[1]), pn=pull(nf[0])))
    P('%-9s %5.2f (%4.2f,%4.2f)  %6.2f %6.2f %6.2f | %6.2f (%5.2f, %5.2f) | %+6.2f %+6.2f %+7.1f %+7.1f'
      % (d['name'], obs / 1e7, em / 1e7, ep / 1e7, law[0] / 1e7, law[1] / 1e7, law[2] / 1e7, nf[0] / 1e7, nf[1] / 1e7,
         nf[2] / 1e7, np.log10(law[1] / obs), np.log10(nf[0] / obs), pull(law[1]), pull(nf[0])))
P('  (law density is the lam=1 charge without cohesion: the v27 says the law alone is steeper than the data in dwarf'
  ' centres and that kappa = 0.1 kpc^2 lowers it ; NFW c from Dutton-Maccio 2014, z = 0)')
for grp, names in (('dIrr', None), ('dSph', None)):
    sel = [b for b in B if b['type'] == grp]
    P('  %s: median |log law_f2/obs| = %.2f dex ; median |log NFW/obs| = %.2f dex ; chi2 law(f=2) = %.1f ; chi2 NFW = %.1f (n=%d)'
      % (grp, np.median([abs(np.log10(b['law'][1] / b['obs'])) for b in sel]),
         np.median([abs(np.log10(b['nfw'][0] / b['obs'])) for b in sel]),
         sum(b['pl']**2 for b in sel), sum(b['pn']**2 for b in sel), len(sel)))
for nm in ('Aquarius', 'CVnIdwA'):
    b = [x for x in B if x['name'] == nm][0]
    P('  %s: law (f=1..3) / obs = %.2f-%.2f ; NFW / obs = %.2f (M200 range %.2f-%.2f)'
      % (nm, min(b['law']) / b['obs'], max(b['law']) / b['obs'], b['nfw'][0] / b['obs'], b['nfw'][1] / b['obs'], b['nfw'][2] / b['obs']))

# ---------------- Part C: isolated LVDB dwarfs (855), law sigma ----------------
P('\n## Part C: isolated Local-Group dwarfs (LVDB, 855 list), law sigma (exact virial, Plummer a = r_h, isolated)')
P('name        logM*  logMHI  M_b(M/L=2)[1e6]  sig_obs (-,+)   sig_law M/L=1  2  3   gap(M/L=3)[err]  verdict')
def sig_virial(Mb, a):
    rr = np.geomspace(1e-4 * a, 300 * a, 20000)
    Mr = plummer_M(rr, Mb, a)
    gb = G * Mr / rr**2
    q = np.array([q_law(x) for x in gb])
    rho = 3 * Mb / (4 * np.pi * a**3) * (1 + rr**2 / a**2)**-2.5
    W = simpson(4 * np.pi * rr**2 * rho * rr * (gb + q), x=rr)
    return np.sqrt(W / (3 * Mb))
for t in rows(DATA + 'isolated_855.csv'):
    lms = float(t['logMs']); lhi = float(t['logMHI']) if t['logMHI'] else -np.inf
    a = float(t['rh']) / 1e3
    s_obs, em, ep = float(t['sig']), float(t['em']), float(t['ep'])
    sl = []
    for ml in (1, 2, 3):
        Mb = 10**lms * ml / 2 + 1.33 * (10**lhi if np.isfinite(lhi) else 0.0)
        sl.append(sig_virial(Mb, a))
    gap = (s_obs - sl[2]) / em if s_obs > sl[2] else (s_obs - sl[0]) / ep if s_obs < sl[0] else 0.0
    ver = 'law OK (<2 err)' if abs(gap) < 2 else ('law too LOW' if gap > 0 else 'law too HIGH')
    Mb2 = 10**lms + 1.33 * (10**lhi if np.isfinite(lhi) else 0.0)
    P('%-11s %5.2f %6.2f %9.2f        %5.1f (%3.1f,%3.1f)   %5.2f %5.2f %5.2f   %+5.1f   %s'
      % (t['nom'], lms, lhi if np.isfinite(lhi) else float('nan'), Mb2 / 1e6, s_obs, em, ep, sl[0], sl[1], sl[2], gap, ver))
P('  check deep-MOND closed form sigma^4 = (4/81) G M a0 for Aquarius (M/L=2): %.2f km/s'
  % ((4 / 81 * G * (10**6.42 + 1.33 * 10**6.54) * A0)**0.25))

open('/home/claude/gkr/dossier_1237/V/v1_data_out.txt', 'w').write('\n'.join(out) + '\n')
