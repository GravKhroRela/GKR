"""1211 (E): how precisely do the data fix the support postulate U''_pol(0) = 4 pi G?

Deformed v26 law: eps*q + V'(q) = g_b, g = g_b + q, with V'(p) = 2p[(1 - p/a0)^(-1/2) - 1].
eps = U''_pol(0)/(4 pi G) - 1 (= delta of dossier 1200).
Data: SPARC (selection of 1206) and KiDS isolated lenses (Brouwer et al. 2021, full covariance).
"""
import glob, os
import numpy as np
from scipy.optimize import minimize_scalar, minimize

A0 = 1.132e-10                      # m/s^2
KPC = 3.0857e19
CONV = 1e6/KPC                      # (km/s)^2/kpc -> m/s^2
SPARC = "/home/claude/depot_gkr/data/sparc"
LENS = "/home/claude/depot_gkr/data/astro/content/06_lensing_brouwer_mistele/brouwer"
rng = np.random.default_rng(1211)

# ---------------- law (units of a0) ----------------
def Vp(p):
    return 2*p*((1 - p)**-0.5 - 1)

from functools import lru_cache
@lru_cache(maxsize=None)
def law_table(eps, n=6000):
    """Return (log b, log q) for the physical branch of eps*q + V'(q) = b, b > 0."""
    if eps >= 0:
        qlo = 1e-12
    else:
        # positive root of eps*q + V'(q) = 0 (spontaneous field)
        from scipy.optimize import brentq
        qlo = brentq(lambda q: eps*q + Vp(q), 1e-14, 1 - 1e-14) if eps*1e-6 + Vp(1e-6) < 0 else 1e-12
    x = np.linspace(0, 1, n)
    q = qlo + (1 - 1e-12 - qlo)*(np.expm1(25*x)/np.expm1(25))
    q = q[q > qlo]
    b = eps*q + Vp(q)
    ok = b > 0
    return np.log(b[ok]), np.log(q[ok])

def g_model(gb, eps, a0=1.0):
    """gb, a0 in units of A0; returns g in units of A0."""
    lb, lq = law_table(float(eps))
    u = np.log(gb/a0)
    q = np.exp(np.interp(u, lb, lq, left=-np.inf))
    # below table (b -> 0): eps>0 Newtonian-like q = b/eps ; eps<0 q -> q*; eps=0 q = sqrt(b)
    low = u < lb[0]
    if np.any(low):
        b = np.exp(u[low])
        if eps > 0:
            q[low] = b/eps
        elif eps < 0:
            q[low] = np.exp(lq[0])
        else:
            q[low] = np.sqrt(b)
    return gb + a0*q

# ---------------- SPARC ----------------
tab = {}
for line in open(f"{SPARC}/SPARC_Lelli2016c.mrt"):
    w = line.split()
    if len(w) < 18: continue
    try:
        inc = float(w[5]); Q = int(w[17]); int(w[1])
    except ValueError:
        continue
    tab[w[0]] = (inc, Q)
gals = []
for f in sorted(glob.glob(f"{SPARC}/rotmod/*_rotmod.dat")):
    name = os.path.basename(f).replace("_rotmod.dat", "")
    if name not in tab: continue
    inc, Q = tab[name]
    if Q > 2 or inc < 30: continue
    d = np.loadtxt(f)
    R, V, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    m = (R > 0) & (V > 0) & (eV/V < 0.1)
    if m.sum() == 0: continue
    g = dict(name=name, R=R[m], V=V[m], eV=eV[m], Vg=Vg[m], Vd=Vd[m], Vb=Vb[m])
    g['lgo'] = np.log10(g['V']**2/g['R']*CONV/A0)
    g['sobs'] = 2/np.log(10)*g['eV']/g['V']
    g['hasb'] = bool(np.any(g['Vb'] > 0))
    gals.append(g)
NG = len(gals)
print(f"SPARC: {NG} galaxies, {sum(len(g['R']) for g in gals)} points")

def gbar(g, ud, ub):
    return (g['Vg']*np.abs(g['Vg']) + ud*g['Vd']**2 + ub*g['Vb']**2)/g['R']*CONV/A0

def gal_nll(g, eps, sint, ud=0.5, ub=0.7, a0=1.0):
    gb = gbar(g, ud, ub); ok = gb > 0
    if not ok.any(): return 0.0
    s2 = g['sobs'][ok]**2 + sint**2
    r = g['lgo'][ok] - np.log10(g_model(gb[ok], eps, a0))
    return 0.5*np.sum(r*r/s2 + np.log(2*np.pi*s2))

def gal_nll_free(g, eps, sint, a0=1.0, prior=0.1):
    def f(x):
        ub = 0.7*10**x[1] if g['hasb'] else 0.7
        pen = 0.5*(x[0]/prior)**2 + (0.5*(x[1]/prior)**2 if g['hasb'] else 0)
        return gal_nll(g, eps, sint, 0.5*10**x[0], ub, a0) + pen
    return minimize(f, [0.0, 0.0], method="Nelder-Mead",
                    options=dict(xatol=1e-3, fatol=1e-4, maxiter=400)).fun

EPS = np.round(np.linspace(-0.15, 0.25, 41), 4)

def profile(mode, a0=1.0):
    # best sint at eps = 0, then per-galaxy curves at that sint
    fun = gal_nll if mode == "fixed" else gal_nll_free
    res = minimize_scalar(lambda ls: sum(fun(g, 0.0, np.exp(ls), a0=a0) for g in gals),
                          bounds=(np.log(0.01), np.log(0.3)), method="bounded",
                          options=dict(xatol=2e-2))
    sint = np.exp(res.x)   # intrinsic scatter refitted for each mode
    curves = np.array([[fun(g, e, sint, a0=a0) for e in EPS] for g in gals])   # NG x NEPS
    return sint, curves

def summarise(label, curves):
    tot = curves.sum(0)
    i = np.argmin(tot); d2 = 2*(tot - tot[i])
    # 95% profile interval (Delta chi2 = 3.84), naive
    inside = EPS[d2 < 3.84]
    best = []
    for _ in range(300):
        idx = rng.integers(0, NG, NG)
        best.append(EPS[np.argmin(curves[idx].sum(0))])
    best = np.array(best)
    lo, hi = np.percentile(best, [2.5, 97.5])
    print(f"{label}: best eps = {EPS[i]:+.4f}; naive 95% [{inside.min():+.4f}, {inside.max():+.4f}]; "
          f"bootstrap 95% [{lo:+.4f}, {hi:+.4f}]; d2(eps=0) = {d2[np.argmin(abs(EPS))]:.2f}")
    return EPS[i], (inside.min(), inside.max()), (lo, hi)

out = {}
for mode in ("fixed", "free"):
    for a0 in (1.0,):
        sint, curves = profile(mode, a0)
        print(f"[{mode} Upsilon, a0 = {a0:.3f} A0] sint = {sint:.4f}")
        out[mode] = summarise(f"  SPARC {mode}", curves)
        np.save(f"/home/claude/gkr/dossier_1211/E/curves_{mode}.npy", curves)

# a0 free (Upsilon fixed): 2D grid eps x a0, per-galaxy curves, profile over a0, bootstrap over galaxies
A0G = np.exp(np.linspace(np.log(0.6), np.log(1.6), 21))
sint0 = 0.1231
C2 = np.array([[[gal_nll(g, e, sint0, a0=a) for a in A0G] for e in EPS] for g in gals])   # NG x NEPS x NA0
prof = C2.sum(0).min(1); i = np.argmin(prof); d2 = 2*(prof - prof[i])
ja = np.argmin(C2.sum(0)[i])
bb = []
for _ in range(300):
    idx = rng.integers(0, NG, NG)
    bb.append(EPS[np.argmin(C2[idx].sum(0).min(1))])
lo, hi = np.percentile(bb, [2.5, 97.5])
print(f"a0 free (Upsilon fixed): best eps = {EPS[i]:+.3f} with a0 = {A0G[ja]:.3f} A0; "
      f"naive 95% [{EPS[d2<3.84].min():+.3f}, {EPS[d2<3.84].max():+.3f}]; bootstrap 95% [{lo:+.3f}, {hi:+.3f}]; "
      f"d2(eps=0) = {d2[np.argmin(abs(EPS))]:.2f}")
for e in (-0.1, -0.05, 0.0, 0.05, 0.1):
    k = np.argmin(abs(EPS - e)); print(f"   eps = {EPS[k]:+.2f}: best a0 = {A0G[np.argmin(C2.sum(0)[k])]:.3f} A0")

# Upsilon free AND a0 free (coarse a0 grid)
A0F = np.array([0.85, 0.93, 1.0, 1.08, 1.17, 1.26])
sintf = 0.0608
CF = np.array([[[gal_nll_free(g, e, sintf, a0=a) for a in A0F] for e in EPS] for g in gals])
proff = CF.sum(0).min(1); i = np.argmin(proff); d2 = 2*(proff - proff[i])
bb = [EPS[np.argmin(CF[rng.integers(0, NG, NG)].sum(0).min(1))] for _ in range(300)]
lo, hi = np.percentile(bb, [2.5, 97.5])
print(f"Upsilon free + a0 free: best eps = {EPS[i]:+.3f} (a0 = {A0F[np.argmin(CF.sum(0)[i])]:.2f} A0); "
      f"bootstrap 95% [{lo:+.3f}, {hi:+.3f}]; d2(eps=0) = {d2[np.argmin(abs(EPS))]:.2f}")

# deepest points: where do they sit?
gbs = np.concatenate([gbar(g, 0.5, 0.7) for g in gals])
gbs = gbs[gbs > 0]
print(f"SPARC g_b/a0: min {gbs.min():.2e}, 1% {np.percentile(gbs,1):.2e}, 10% {np.percentile(gbs,10):.2e}")

# ---------------- KiDS lenses ----------------
G_SI = 6.674e-11
MSUN_PC2 = 1.989e30/(3.0857e16)**2           # kg/m^2
for FILE in ("Fig-4-5-C1_RAR-KiDS-isolated", "Fig-4_RAR-KiDS-isolated_hotgas"):
  print(f"--- {FILE}")
  d = np.loadtxt(f"{LENS}/{FILE}_Nobins.txt")
  gb_l = d[:, 0]/A0
  gobs = 4*G_SI*(d[:, 1]/d[:, 4])*MSUN_PC2/A0          # multiplicative bias correction (README)
  c = np.loadtxt(f"{LENS}/{FILE}_covmatrix.txt")
  n = len(gb_l)
  cov = (c[:, 4]/c[:, 6]).reshape(n, n)*(4*G_SI*MSUN_PC2/A0)**2
  print(f"KiDS: {n} bins, g_b/a0 from {gb_l.min():.1e} to {gb_l.max():.1e}")
  EPSL = np.linspace(-0.2, 0.2, 401)
  for label, sel in (("all bins", np.ones(n, bool)), ("g_b > 1e-13 m/s^2 (r <~ 300 kpc)", d[:, 0] > 1e-13)):
    ci = np.linalg.inv(cov[np.ix_(sel, sel)])
    chi = np.array([(lambda r: r @ ci @ r)(gobs[sel] - g_model(gb_l[sel], e)) for e in EPSL])
    j = np.argmin(chi); ins = EPSL[chi - chi[j] < 3.84]
    chia = np.array([[(lambda r: r @ ci @ r)(gobs[sel] - g_model(gb_l[sel], e, a)) for a in A0G] for e in EPSL[::10]])
    ka = np.unravel_index(np.argmin(chia), chia.shape)
    print(f"  {label}, a0 free: best eps = {EPSL[::10][ka[0]]:+.3f}, a0 = {A0G[ka[1]]:.3f} A0, chi2 = {chia.min():.1f}; "
          f"min chi2 at eps = 0: {chia[np.argmin(abs(EPSL[::10]))].min():.1f}")
    print(f"  {label}: best eps = {EPSL[j]:+.4f}, chi2 = {chi[j]:.1f}/{sel.sum()-1}, "
          f"95% [{ins.min():+.4f}, {ins.max():+.4f}], chi2(eps=0) = {chi[np.argmin(abs(EPSL))]:.1f}")
