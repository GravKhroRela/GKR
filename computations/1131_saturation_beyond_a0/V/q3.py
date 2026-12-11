"""Q3(a) SPARC: fraction of points where the phantom charge field reaches a0; Q3(c) Coma UDGs vs r_p."""
import os, sys, glob, csv; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import brentq
from common import *

D = '/home/claude/depot_gkr/data/sparc/rotmod'
files = sorted(glob.glob(os.path.join(D, '*_rotmod.dat')))
allq, allqlaw, alle, gal_hit, gbar_all = [], [], [], set(), []
for f in files:
    a = np.loadtxt(f, comments='#')
    if a.ndim == 1:
        a = a[None, :]
    R, Vo, eV, Vg, Vd, Vb = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5]
    m = R > 0
    R, Vo, eV, Vg, Vd, Vb = R[m], Vo[m], eV[m], Vg[m], Vd[m], Vb[m]
    Vbar2 = Vg * np.abs(Vg) + 0.5 * Vd * np.abs(Vd) + 0.7 * Vb * np.abs(Vb)
    gobs = Vo**2 / R
    gbar = Vbar2 / R
    q = gobs - gbar                         # observed phantom (charge) field
    eq = 2 * Vo * eV / R                    # error on gobs
    glaw = law_g_from_gN(np.clip(gbar, 0, None))
    qlaw = glaw - np.clip(gbar, 0, None)
    allq.append(q); alle.append(eq); allqlaw.append(qlaw); gbar_all.append(gbar)
    if np.any(q >= A0):
        gal_hit.add(os.path.basename(f).replace('_rotmod.dat', ''))
q = np.concatenate(allq); e = np.concatenate(alle); ql = np.concatenate(allqlaw); gb = np.concatenate(gbar_all)
N = len(q)
print(f"SPARC: {len(files)} galaxies, {N} points (Upsilon_d = 0.5, Upsilon_b = 0.7)")
print(f"  law (model) phantom field: max q_law/a0 = {ql.max()/A0:.4f} -> points with q_law >= a0: 0 (strictly < a0)")
for thr in [1.0, 0.9, 0.8]:
    k = np.sum(q >= thr * A0)
    print(f"  observed q = gobs - gbar >= {thr} a0: {k} points = {100*k/N:.2f} %")
k1 = np.sum(q - e >= A0); k2 = np.sum(q - 2 * e >= A0)
print(f"  q - 1 sigma >= a0: {k1} ({100*k1/N:.2f} %);  q - 2 sigma >= a0: {k2} ({100*k2/N:.2f} %)")
print(f"  galaxies with at least one point q >= a0: {len(gal_hit)}: {sorted(gal_hit)}")
print(f"  max observed q/a0 = {q.max()/A0:.2f}")

# Coma UDGs vs r_p
rows = list(csv.DictReader([l for l in open('/home/claude/gkr/dossier_1126/data/freundlich22_table1.csv') if not l.startswith('#')]))
for c in [None, 4.0]:
    n = NFW(1.3e15, c=c)
    rp = brentq(lambda r: FC * n.rho(r) - RHO_SAT - PEN['coex'] * RHOBAR_C, 1e-4, n.R200)
    dp = np.array([float(r['d_kpc']) for r in rows]); dm = np.array([float(r['dmean_kpc']) for r in rows])
    print(f"Coma M200=1.3e15 c={n.c:.2f}: r_p = {rp:.1f} kpc ; projected d = {dp.min():.0f}-{dp.max():.0f} kpc "
          f"(min/r_p = {dp.min()/rp:.1f}), 3D mean = {dm.min():.0f}-{dm.max():.0f} (min/r_p = {dm.min()/rp:.1f}); "
          f"outside: {np.sum(dp > rp)}/11 (proj), {np.sum(dm > rp)}/11 (3D)")
    # also vs r(q = a0), the v26.2 frozen radius, for reference
    print(f"   reference r(q=a0) = {r_qa0(n):.0f} kpc ; projected inside it: {np.sum(dp < r_qa0(n))}/11, 3D: {np.sum(dm < r_qa0(n))}/11")

# diagnostics: where are the q_obs >= a0 points?
hit = q >= A0
for lo, hi in [(0, 0.3), (0.3, 1), (1, 3), (3, 10), (10, 1e9)]:
    s = (gb >= lo * A0) & (gb < hi * A0)
    if s.sum():
        print(f"  gbar/a0 in [{lo},{hi}): {s.sum():4d} pts, q_obs>=a0: {100*hit[s].mean():5.1f} %, "
              f"median q_law/a0 = {np.median(ql[s])/A0:.3f}, median q_obs/a0 = {np.median(q[s])/A0:.3f}, "
              f"median sigma(gobs)/a0 = {np.median(e[s])/A0:.3f}")
print(f"  hit points with gbar < a0: {np.sum(hit & (gb < A0))} ({100*np.sum(hit & (gb < A0))/N:.2f} %); "
      f"with gbar < a0 and q - 2 sigma >= a0: {np.sum((q - 2*e >= A0) & (gb < A0))} ({100*np.sum((q - 2*e >= A0) & (gb < A0))/N:.2f} %)")
