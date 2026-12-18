"""Q1: switching-threshold window for the hybrid (verifier V, dossier 1208)."""
import glob, os
import numpy as np
from hybrid_model import A0, a_of_gN, gN_of_a

KPC = 3.0857e19
GM_SUN = 1.32712440018e20
AU = 1.495978707e11
BOUND_SAT = 1e-14   # m/s^2 (Cassini range residuals; Iorio 2011: <3e-14 from Saturn perihelion)

files = sorted(glob.glob('/home/claude/depot_gkr/data/sparc/rotmod/*_rotmod.dat'))
rows = []
for f in files:
    name = os.path.basename(f).replace('_rotmod.dat', '')
    d = np.loadtxt(f, comments='#')
    R, Vo, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    for i in range(len(R)):
        rows.append((name, R[i], Vo[i], Vg[i], Vd[i], Vb[i]))
print(f"SPARC: {len(files)} galaxies, {len(rows)} points")

def gbar(Vg, Vd, Vb, Yd, Yb, R):
    v2 = Vg*abs(Vg) + Yd*Vd*abs(Vd) + Yb*Vb*abs(Vb)
    return v2*1e6/(R*KPC)

names = np.array([r[0] for r in rows])
R = np.array([r[1] for r in rows]); Vo = np.array([r[2] for r in rows])
Vg = np.array([r[3] for r in rows]); Vd = np.array([r[4] for r in rows]); Vb = np.array([r[5] for r in rows])
gobs = Vo**2*1e6/(R*KPC)
for Yd, Yb in [(0.5, 0.7), (0.7, 0.9)]:
    gb = gbar(Vg, Vd, Vb, Yd, Yb, R)
    idx = np.argsort(gb)[::-1][:8]
    print(f"\nUpsilon_disk={Yd}, Upsilon_bul={Yb}: max g_bar = {gb.max():.3e} m/s^2 = {gb.max()/A0:.1f} a0")
    print("  top points: galaxy, R[kpc], g_bar/a0, g_obs/a0")
    for i in idx:
        print(f"   {names[i]:12s} {R[i]:6.2f} {gb[i]/A0:8.1f} {gobs[i]/A0:8.1f}")
    for q in [99, 99.9]:
        print(f"  percentile {q}% of g_bar: {np.percentile(gb, q)/A0:.1f} a0")
    print(f"  fraction of points with g_bar > 10 a0: {np.mean(gb > 10*A0):.4f}; > 30 a0: {np.mean(gb > 30*A0):.4f}")
print(f"\nmax g_obs = {gobs.max():.3e} = {gobs.max()/A0:.1f} a0 ({names[np.argmax(gobs)]}, R={R[np.argmax(gobs)]} kpc)")

# Hybrid vs Newton at high g_bar: relative excess (a - gN)/gN, active phase
print("\nActive-phase relative excess a/gN - 1 at high field:")
for x in [3, 10, 30, 100, 300, 1000]:
    a = a_of_gN(x*A0); print(f"  gN={x:5d} a0 -> a/gN - 1 = {a/(x*A0) - 1:.4f}")

# Order-of-magnitude accelerations in compact baryonic systems (point-mass/enclosed-mass estimates)
G = 6.674e-11; MSUN = 1.989e30; PC = KPC/1e3
print("\nIllustrative enclosed-mass accelerations GM(<r)/r^2 (order of magnitude, assumed masses):")
for label, M, r in [("MW bulge, M(<1 kpc)~3e9 Msun", 3e9, 1000), ("giant E, M*(<Re=3 kpc)~5e10", 5e10, 3000),
                    ("giant E core, M(<100 pc)~5e9", 5e9, 100), ("nuclear star cluster 1e7 Msun, 5 pc", 1e7, 5),
                    ("globular cluster core 1e5 Msun, 1 pc", 1e5, 1), ("open cluster 1e3 Msun, 2 pc", 1e3, 2)]:
    g = G*M*MSUN/(r*PC)**2
    print(f"  {label:42s}: {g:.2e} m/s^2 = {g/A0:9.1f} a0")

print("\nSolar accelerations:")
for label, rau in [("Earth 1 AU", 1.0), ("Saturn 9.58 AU", 9.58), ("Uranus 19.2 AU", 19.2), ("Neptune 30.07 AU", 30.07), ("100 AU", 100.0)]:
    g = GM_SUN/(rau*AU)**2
    print(f"  {label:18s}: {g:.3e} m/s^2 = {g/A0:.3e} a0")
gS = GM_SUN/(9.58*AU)**2
lam_max = BOUND_SAT/A0
print(f"\nRequirement at Saturn (independent phase field lambda): lambda < {BOUND_SAT:.0e}/a0 = {lam_max:.2e}")
print("Check with model: residual a - gN at Saturn for lambda = lam_max:",
      (gS - gN_of_a(gS, lam=lam_max)), "m/s^2")
print("If lambda = lambda(a) enters the energy explicitly, residual = a0 (lambda + a lambda'(a)) (to O(a0^2/a)):")
print("  for lambda = (a_th/a)^n tail: residual = |1 - n| lambda a0")
print("\nMax threshold a_th (units a0) compatible with Saturn for lambda = 1/(1+(a/a_th)^n):")
for n in [1, 2, 3, 4, 6, 8, np.inf]:
    if np.isinf(n):
        print(f"  step function: a_th < {gS/A0:.2e} a0"); continue
    # independent phase field: lambda(aS) < lam_max
    th1 = gS/A0*(1/lam_max - 1)**(-1/n)
    fac = abs(1 - n) if n != 1 else 0.0
    th2 = gS/A0*(fac/lam_max)**(-1/n) if fac > 0 else np.inf
    print(f"  n={n}: a_th < {th1:.3e} a0 (phase field) ; < {th2:.3e} a0 (lambda(a) in energy)")

print("\nFrozen-bubble radius r = sqrt(GM_sun/a_th):")
for k in [1e3, 1e4, 1e5]:
    r = np.sqrt(GM_SUN/(k*A0))
    print(f"  a_th = {k:.0e} a0 : r = {r:.3e} m = {r/AU:.1f} AU")
# radius where Sun's field equals 1.8 a0 (Galactic field at Sun) and a0
for k in [1.8, 1.0]:
    r = np.sqrt(GM_SUN/(k*A0)); print(f"  g_sun = {k} a0 at r = {r/AU:.0f} AU = {r/AU/206265*1e3:.1f} mpc")

# High-acceleration SPARC points: is the active-phase residual (+a0) visible? (Upsilon 0.5/0.7)
gb = gbar(Vg, Vd, Vb, 0.5, 0.7, R)
ok = gb > 0
pred_h = np.array([a_of_gN(g) if g > 0 else np.nan for g in gb])
pred_m = gb/(1 - np.exp(-np.sqrt(np.where(ok, gb, 1)/A0)))
print("\nSPARC residuals log10(g_obs/g_pred), Upsilon 0.5/0.7 (median [16,84] pct):")
for lo, hi in [(3, 10), (10, 30), (30, 100)]:
    sel = ok & (gb > lo*A0) & (gb <= hi*A0)
    for lab, p in [("Newton", gb), ("hybrid", pred_h), ("McGaugh", pred_m)]:
        r = np.log10(gobs[sel]/p[sel])
        print(f"  g_bar in ({lo},{hi}] a0, N={sel.sum():4d}, {lab:8s}: {np.median(r):+.3f} [{np.percentile(r,16):+.3f},{np.percentile(r,84):+.3f}]")
