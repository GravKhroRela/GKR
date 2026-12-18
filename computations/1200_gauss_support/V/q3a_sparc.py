"""Q3(a): observational bound on delta from SPARC (RAR + BTFR), read-only data.
Law with delta:  g = g_b + q,  delta q + V'(q) = g_b,  V'(q) = 2q[(1-q/a0)^(-1/2)-1].
RAR: Y_disk=0.5, Y_bul=0.7; Q<=2, i>=30 deg, errV/V<0.1 (McGaugh+2016 cuts).
Fit (log a0, delta, sigma_int) by maximum likelihood in log g_obs; galaxy bootstrap; Y systematics.
BTFR: galaxy-by-galaxy shift of log V_flat induced by delta (mean shift absorbed by a0),
compared with the orthogonal intrinsic scatter 0.026 dex (Lelli+2019; ~0.027 dex in log V).
"""
import numpy as np, os
from scipy.optimize import minimize
rng = np.random.default_rng(12345)
SP = '/home/claude/depot_gkr/data/sparc'
A0 = 3493.0   # (km/s)^2/kpc  = 1.132e-10 m/s^2
out = []; P = out.append

# ---- read MRT
gal = {}
lines = open(os.path.join(SP, 'SPARC_Lelli2016c.mrt')).read().splitlines()
for L in lines:
    t = L.split()
    # data rows: name T D eD fD Inc eInc L eL Reff SBeff Rdisk SBdisk MHI RHI Vflat eVflat Q Ref
    if len(t) < 18: continue
    try:
        name = t[0]; T = int(t[1]); D = float(t[2]); inc = float(t[5]); Lum = float(t[7])
        MHI = float(t[13]); Vf = float(t[15]); eVf = float(t[16]); Q = int(t[17])
    except ValueError:
        continue
    gal[name] = dict(D=D, inc=inc, L=Lum, MHI=MHI, Vf=Vf, eVf=eVf, Q=Q)
P(f"MRT galaxies read: {len(gal)}")

def load(name):
    a = np.loadtxt(os.path.join(SP, 'rotmod', f'{name}_rotmod.dat'), comments='#')
    return a  # R Vobs errV Vgas Vdisk Vbul SBd SBb

def gbar_of(a, Yd=0.5, Yb=0.7):
    R, Vo, eV, Vg, Vd, Vb = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5]
    return (Vg*np.abs(Vg) + Yd*Vd*np.abs(Vd) + Yb*Vb*np.abs(Vb))/R

def build(Yd=0.5, Yb=0.7):
    gb, go, sg, gid = [], [], [], []
    for i, (n, g) in enumerate(sorted(gal.items())):
        if g['Q'] > 2 or g['inc'] < 30: continue
        f = os.path.join(SP, 'rotmod', f'{n}_rotmod.dat')
        if not os.path.exists(f): continue
        a = load(n)
        R, Vo, eV = a[:, 0], a[:, 1], a[:, 2]
        gbv = gbar_of(a, Yd, Yb)
        m = (Vo > 0) & (eV/Vo < 0.1) & (gbv > 0) & (R > 0)
        gb += list(gbv[m]); go += list(Vo[m]**2/R[m]); sg += list(2*eV[m]/Vo[m]/np.log(10)); gid += [i]*m.sum()
    return np.array(gb), np.array(go), np.array(sg), np.array(gid)

def Vp(x): return 2*x*((1-x)**-0.5 - 1)
def q_of(yb, delta):
    """vectorised bisection for x in (xlo,1): delta x + V'(x) = yb"""
    yb = np.asarray(yb, float)
    lo = np.zeros_like(yb)
    if delta < 0:
        # x* with delta + V'(x)/x = 0 : (1-x)^(-1/2) = 1 - delta/2
        lo[:] = 1 - (1 - delta/2)**-2
    hi = np.ones_like(yb)*(1-1e-15)
    for _ in range(80):
        mid = 0.5*(lo+hi)
        f = delta*mid + Vp(mid) - yb
        lo = np.where(f < 0, mid, lo); hi = np.where(f >= 0, mid, hi)
    return 0.5*(lo+hi)
def model(gb, a0, delta):
    return gb + a0*q_of(gb/a0, delta)

def nll(theta, gb, go, sg):
    la0, delta, lsi = theta
    if not (-0.5 < delta < 0.5): return 1e30
    a0 = 10**la0; si = np.exp(lsi)
    r = np.log10(go) - np.log10(model(gb, a0, delta))
    s2 = sg**2 + si**2
    return 0.5*np.sum(r*r/s2 + np.log(s2))

def fit(gb, go, sg, fix_delta=None):
    if fix_delta is None:
        f = lambda t: nll(t, gb, go, sg)
        best = None
        for d0 in (-0.02, 0.0, 0.02):
            r = minimize(f, [np.log10(A0), d0, np.log(0.08)], method='Nelder-Mead',
                         options=dict(xatol=1e-6, fatol=1e-6, maxiter=4000))
            if best is None or r.fun < best.fun: best = r
        return best
    f = lambda t: nll([t[0], fix_delta, t[1]], gb, go, sg)
    return minimize(f, [np.log10(A0), np.log(0.08)], method='Nelder-Mead', options=dict(xatol=1e-6, fatol=1e-6))

gb, go, sg, gid = build()
P(f"RAR points kept: {len(gb)} from {len(np.unique(gid))} galaxies; g_b/a0 range {gb.min()/A0:.2e} .. {gb.max()/A0:.2e}")
P(f"  points with g_b < 1e-2 a0: {(gb < 1e-2*A0).sum()} ; < 3e-2 a0: {(gb < 3e-2*A0).sum()}")

# delta = 0 law with fixed a0: binned residuals
r0 = np.log10(go) - np.log10(model(gb, A0, 0.0))
P("\nResiduals log10(g_obs/g_law), delta=0, a0=1.132e-10 fixed (mean, std, N) by g_b bin:")
edges = np.array([1e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1, 3, 30])*A0
for a, b in zip(edges[:-1], edges[1:]):
    m = (gb >= a) & (gb < b)
    if m.sum(): P(f"  g_b/a0 in [{a/A0:6.3f},{b/A0:6.2f}): mean={r0[m].mean():+.4f} std={r0[m].std():.4f} N={m.sum()}")

best = fit(gb, go, sg)
la0, dlt, lsi = best.x
P(f"\nML fit (a0, delta, sigma_int free): a0={10**la0/A0*1.132:.4f}e-10 m/s^2, delta={dlt:+.5f}, sigma_int={np.exp(lsi):.4f} dex")
# profile likelihood in delta
P("Profile -2 Delta lnL in delta:")
prof = []
for d in [-0.03, -0.02, -0.01, -0.005, 0.0, 0.005, 0.01, 0.02, 0.03]:
    r = fit(gb, go, sg, fix_delta=d)
    prof.append((d, 2*(r.fun - best.fun), 10**r.x[0]/A0*1.132))
    P(f"  delta={d:+.3f}: 2DlnL={2*(r.fun-best.fun):8.2f}   a0_best={10**r.x[0]/A0*1.132:.4f}e-10")

# bootstrap over galaxies
ug = np.unique(gid); bs = []
for b in range(150):
    pick = rng.choice(ug, len(ug), replace=True)
    idx = np.concatenate([np.where(gid == g)[0] for g in pick])
    r = minimize(lambda t: nll(t, gb[idx], go[idx], sg[idx]), best.x, method='Nelder-Mead',
                 options=dict(xatol=1e-5, fatol=1e-5, maxiter=2000))
    bs.append(r.x[1])
bs = np.array(bs)
P(f"Galaxy bootstrap (150): delta = {np.median(bs):+.5f}, 68% [{np.percentile(bs,16):+.5f},{np.percentile(bs,84):+.5f}], 95% [{np.percentile(bs,2.5):+.5f},{np.percentile(bs,97.5):+.5f}]")

# systematics: Y_disk, low-acceleration subset
P("\nSystematics on delta (ML):")
for Yd, Yb in [(0.4, 0.6), (0.6, 0.8), (0.5, 0.7)]:
    g1, o1, s1, _ = build(Yd, Yb)
    r = fit(g1, o1, s1)
    P(f"  Y_disk={Yd}, Y_bul={Yb}: delta={r.x[1]:+.5f}, a0={10**r.x[0]/A0*1.132:.4f}e-10, sigma_int={np.exp(r.x[2]):.4f}")
m = gb < 0.3*A0
r = fit(gb[m], go[m], sg[m])
P(f"  only g_b < 0.3 a0 (N={m.sum()}): delta={r.x[1]:+.5f}, a0={10**r.x[0]/A0*1.132:.4f}e-10")
m = gb < 3*A0
r = fit(gb[m], go[m], sg[m])
P(f"  only g_b < 3 a0 (N={m.sum()}): delta={r.x[1]:+.5f}, a0={10**r.x[0]/A0*1.132:.4f}e-10")

# ---- BTFR
P("\nBTFR: delta-induced shift of log V_flat (outer points, Y=0.5/0.7), mean removed (absorbed by a0)")
rows = []
for n, g in sorted(gal.items()):
    if g['Q'] > 2 or g['inc'] < 30 or g['Vf'] <= 0: continue
    a = load(n); R = a[:, 0]; gbv = gbar_of(a)
    Mb = 0.5*g['L']*1e9 + 1.33*g['MHI']*1e9
    # outer half of the curve, positive g_b
    k = np.arange(len(R)) >= len(R)//2
    k &= gbv > 0
    if k.sum() == 0: continue
    rows.append((n, Mb, g['Vf'], gbv[k]))
P(f"  galaxies with V_flat: {len(rows)} ; median outer g_b/a0 = {np.median([np.median(r[3])/A0 for r in rows]):.3f}, "
  f"10% quantile = {np.percentile([np.median(r[3])/A0 for r in rows], 10):.4f}")
lM = np.log10([r[1] for r in rows]); lV = np.log10([r[2] for r in rows])
for d in [-0.02, -0.01, -0.005, 0.005, 0.01, 0.02]:
    sh = []
    for (n, Mb, Vf, gbo) in rows:
        rat = model(gbo, A0, d)/model(gbo, A0, 0.0)
        sh.append(0.5*np.log10(np.mean(rat)))   # log V shift
    sh = np.array(sh); shc = sh - sh.mean()
    # slope change: fit log M = s log V + b before and after shift
    s0 = np.polyfit(lV, lM, 1)[0]; s1 = np.polyfit(lV + sh, lM, 1)[0]
    P(f"  delta={d:+.3f}: std of log V shift = {shc.std():.4f} dex, max-min = {shc.max()-shc.min():.4f}; "
      f"slope (OLS logM|logV) {s0:.3f} -> {s1:.3f}")
P("  comparison: intrinsic BTFR scatter sigma_perp=0.026 dex <-> ~0.027 dex in log V (slope 3.85)")

open('/home/claude/gkr/dossier_1200/V/q3a_sparc_output.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
