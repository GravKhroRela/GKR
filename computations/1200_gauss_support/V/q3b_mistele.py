"""Q3(b) indicative bound on delta from weak-lensing circular velocities (Mistele et al. 2024, table 1).
Point-mass baryons, M fixed by the law itself (free parameter), a0 = 1.132e-10 m/s^2 fixed.
V^2(R) = R [g_b + q],  g_b = G M / R^2,  delta q + V'(q) = g_b.
Errors: stat (+) syst in quadrature; radial covariances not available -> indicative only.
"""
import numpy as np
from scipy.optimize import minimize_scalar
G = 4.30091e-6; A0 = 3493.0
out = []; P = out.append
fn = '/home/claude/depot_gkr/data/web/mistele24_table1_mrt.txt'
rows = []
for L in open(fn).read().splitlines():
    if len(L) < 33 or not (L.startswith('All') or L.startswith('LTG') or L.startswith('ETG') or L.startswith('GAMA')):
        continue
    sample = L[0:24].strip()
    R = float(L[25:32])
    def fld(a, b):
        s = L[a-1:b].strip() if len(L) >= a else ''
        return float(s) if s else np.nan
    vals = [fld(34, 39), fld(41, 46), fld(48, 53), fld(55, 60), fld(62, 67), fld(69, 74),
            fld(76, 81), fld(83, 88), fld(90, 95), fld(97, 102), fld(104, 109), fld(111, 116)]
    rows.append((sample, R, vals))
P(f"rows read: {len(rows)}")

def Vp(x): return 2*x*((1-x)**-0.5 - 1)
def q_of(yb, delta):
    yb = np.asarray(yb, float); lo = np.zeros_like(yb)
    if delta < 0: lo[:] = 1 - (1 - delta/2)**-2
    hi = np.ones_like(yb)*(1-1e-15)
    for _ in range(90):
        mid = 0.5*(lo+hi); f = delta*mid + Vp(mid) - yb
        lo = np.where(f < 0, mid, lo); hi = np.where(f >= 0, mid, hi)
    return 0.5*(lo+hi)
def vmod(R, M, delta):
    gb = G*M/R**2
    return np.sqrt(R*(gb + A0*q_of(gb/A0, delta)))

def get(sample, b):
    R, V, e = [], [], []
    for s, r, v in rows:
        if s != sample: continue
        Vc, es, ey = v[3*(b-1)], v[3*(b-1)+1], v[3*(b-1)+2]
        if np.isfinite(Vc):
            R.append(r); V.append(Vc); e.append(np.hypot(es, ey))
    return np.array(R), np.array(V), np.array(e)

def chi2_prof(R, V, e, delta):
    f = lambda lM: np.sum(((V - vmod(R, 10**lM, delta))/e)**2)
    r = minimize_scalar(f, bounds=(8, 13), method='bounded', options=dict(xatol=1e-7))
    return r.fun, r.x

deltas = np.concatenate([np.linspace(-0.02, 0.02, 81)])
P("\nMost precise slice check: mean relative error of V per bin (All sample, R<=1 Mpc)")
for b in (1, 2, 3, 4):
    R, V, e = get('All', b); m = R <= 1000
    P(f"  bin {b}: N={m.sum()}, median e/V={np.median(e[m]/V[m]):.3f}")

for sample, bins in [('All', (1, 2, 3, 4)), ('LTG', (1, 2, 3, 4)), ('ETG', (2, 3, 4))]:
    for b in bins:
        for Rmax in (1000, 3000):
            R, V, e = get(sample, b); m = R <= Rmax
            R, V, e = R[m], V[m], e[m]
            c = np.array([chi2_prof(R, V, e, d)[0] for d in deltas])
            i = np.argmin(c); cmin = c[i]
            ok1 = deltas[c - cmin <= 1.0]; ok4 = deltas[c - cmin <= 4.0]
            c0, lM0 = chi2_prof(R, V, e, 0.0)
            # y range probed
            ymin = G*10**lM0/R.max()**2/A0
            P(f"  {sample} bin{b} R<={Rmax:4d} kpc N={len(R):2d}: chi2(delta=0)={c0:6.2f} (logM={lM0:.3f}, g_b,min={ymin:.1e} a0); "
              f"best delta={deltas[i]:+.4f} chi2={cmin:6.2f}; 1sig [{ok1.min():+.4f},{ok1.max():+.4f}] 2sig [{ok4.min():+.4f},{ok4.max():+.4f}]")
P("\nNote: bounds at the edge of the grid (+-0.02) mean the 2-sigma interval extends beyond the grid.")
open('/home/claude/gkr/dossier_1200/V/q3b_mistele_output.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))

# ---- robustness: inner cut (extended baryons / hot gas) and combination of the 4 'All' bins
out2 = []; P2 = out2.append
P2("\nRobustness (All sample):")
for Rmin, Rmax in [(50, 1000), (100, 1000), (100, 3000), (200, 1000)]:
    for b in (3, 4):
        R, V, e = get('All', b); m = (R >= Rmin) & (R <= Rmax); R, V, e = R[m], V[m], e[m]
        c = np.array([chi2_prof(R, V, e, d)[0] for d in deltas]); i = np.argmin(c)
        ok1 = deltas[c - c[i] <= 1]; ok4 = deltas[c - c[i] <= 4]
        P2(f"  bin{b} {Rmin}<=R<={Rmax} N={len(R)}: chi2(0)={chi2_prof(R, V, e, 0.0)[0]:.2f} best={deltas[i]:+.4f} (chi2={c[i]:.2f}) "
           f"1sig [{ok1.min():+.4f},{ok1.max():+.4f}] 2sig [{ok4.min():+.4f},{ok4.max():+.4f}]")
    # combined 4 bins, common delta, separate masses
    tot = np.zeros_like(deltas)
    for b in (1, 2, 3, 4):
        R, V, e = get('All', b); m = (R >= Rmin) & (R <= Rmax); R, V, e = R[m], V[m], e[m]
        tot += np.array([chi2_prof(R, V, e, d)[0] for d in deltas])
    i = np.argmin(tot); ok1 = deltas[tot - tot[i] <= 1]; ok4 = deltas[tot - tot[i] <= 4]
    P2(f"  4 bins combined {Rmin}<=R<={Rmax}: best={deltas[i]:+.4f}, chi2={tot[i]:.2f} vs chi2(0)={tot[np.argmin(np.abs(deltas))]:.2f}; "
       f"1sig [{ok1.min():+.4f},{ok1.max():+.4f}] 2sig [{ok4.min():+.4f},{ok4.max():+.4f}]")
open('/home/claude/gkr/dossier_1200/V/q3b_mistele_output.txt', 'a').write("\n".join(out2) + "\n")
print("\n".join(out2))
