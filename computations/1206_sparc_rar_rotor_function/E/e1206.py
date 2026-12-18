"""1206 (E): SPARC RAR fit with the rotor function of the khronon hybrid (alpha = 2)."""
import glob, os
import numpy as np
from scipy.optimize import brentq, minimize

DATA = "/home/claude/depot_gkr/data/sparc"
A0_SI = 1.2e-10
KPC = 3.0857e19
conv = 1e6 / KPC          # (km/s)^2/kpc -> m/s^2

# ---------- rotor function and hybrid inverse table ----------
def Gp(y): return -3*y*np.sqrt(1/9 + y*y) + 3*y*abs(y)
def Wtp(z):
    if z == 0: return 0.0
    hi = max(1.0, 2*abs(z))
    y = brentq(lambda y: 2*y + Gp(y) - z, -hi, hi, xtol=1e-15, rtol=1e-15)
    return z - y
xg = np.logspace(-6, 5, 2000)                      # x = a/a_rot
hg = np.array([12*Wtp(x/6) for x in xg])           # g_N/(eta a_rot) = h(x)
lh, lx = np.log(hg), np.log(xg)
def hybrid(gN, arot, eta=1.0):
    u = np.log(gN/(eta*arot))
    return arot*np.exp(np.interp(u, lh, lx))
def mcgaugh(gN, a0): return gN/(1 - np.exp(-np.sqrt(gN/a0)))
def simple(gN, a0): return gN/2 + np.sqrt(gN**2/4 + gN*a0)

# ---------- data ----------
tab = {}
for line in open(f"{DATA}/SPARC_Lelli2016c.mrt"):
    w = line.split()
    if len(w) < 18: continue
    try:
        inc = float(w[5]); Q = int(w[17]); int(w[1])
    except ValueError:
        continue
    tab[w[0]] = (inc, Q)
gals = []
for f in sorted(glob.glob(f"{DATA}/rotmod/*_rotmod.dat")):
    name = os.path.basename(f).replace("_rotmod.dat", "")
    if name not in tab: continue
    inc, Q = tab[name]
    if Q > 2 or inc < 30: continue
    d = np.loadtxt(f)
    R, V, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    m = (R > 0) & (V > 0) & (eV/V < 0.1)
    if m.sum() == 0: continue
    gals.append(dict(name=name, R=R[m], V=V[m], eV=eV[m], Vg=Vg[m], Vd=Vd[m], Vb=Vb[m]))
print(f"galaxies: {len(gals)}, points: {sum(len(g['R']) for g in gals)}")

def gbar(g, ud, ub):
    return (g['Vg']*np.abs(g['Vg']) + ud*g['Vd']**2 + ub*g['Vb']**2)/g['R']*conv/A0_SI
for g in gals:
    g['gobs'] = g['V']**2/g['R']*conv/A0_SI
    g['lgo'] = np.log10(g['gobs'])
    g['sobs'] = 2/np.log(10)*g['eV']/g['V']

MODELS = {
    "H1": (lambda gN, p: hybrid(gN, p[0], 1.0), [1.0]),
    "H2": (lambda gN, p: hybrid(gN, p[0], p[1]), [1.0, 1.0]),
    "M":  (lambda gN, p: mcgaugh(gN, p[0]), [1.0]),
    "S":  (lambda gN, p: simple(gN, p[0]), [1.0]),
}

def gal_nll(g, f, p, sint, ud, ub):
    gb = gbar(g, ud, ub); ok = gb > 0
    if ok.sum() == 0: return 0.0, 0
    s2 = g['sobs'][ok]**2 + sint**2
    r = g['lgo'][ok] - np.log10(f(gb[ok], p))
    return 0.5*np.sum(r*r/s2 + np.log(2*np.pi*s2)), ok.sum()

def total_nll(theta, f, npar, mode):
    p = np.exp(theta[:npar]); sint = np.exp(theta[npar])
    tot = 0.0
    for g in gals:
        if mode == "A":
            tot += gal_nll(g, f, p, sint, 0.5, 0.7)[0]
        else:
            hasb = np.any(g['Vb'] > 0)
            def inner(q):
                ud, ub = 0.5*10**q[0], 0.7*10**(q[1] if hasb else 0.0)
                prior = 0.5*(q[0]/0.1)**2 + (0.5*(q[1]/0.1)**2 if hasb else 0.0)
                return gal_nll(g, f, p, sint, ud, ub)[0] + prior
            res = minimize(inner, [0.0, 0.0], method="Nelder-Mead",
                           options=dict(xatol=1e-4, fatol=1e-5, maxiter=400))
            tot += res.fun
    return tot

results = {}
for mode in ["A", "B"]:
    for name, (f, p0) in MODELS.items():
        npar = len(p0)
        th0 = np.r_[np.log(p0), np.log(0.1)]
        res = minimize(total_nll, th0, args=(f, npar, mode), method="Nelder-Mead",
                       options=dict(xatol=1e-4, fatol=1e-3, maxiter=2000 if mode == "A" else 400))
        p = np.exp(res.x[:npar]); sint = np.exp(res.x[npar])
        k = npar + 1
        results[(mode, name)] = (res.fun, p, sint, k)
        print(f"[{mode}] {name}: -lnL={res.fun:.2f}  params={np.round(p,4)}  sigma_int={sint:.4f} dex  AIC={2*res.fun+2*k:.2f}", flush=True)

# residuals per g_bar bin (mode A, best-fit params)
bins = np.array([-3, -2.5, -2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2])
print("\nmedian residual (dex) per log10(gbar/a0) bin, mode A")
print("bin_center " + " ".join(f"{n:>7s}" for n in MODELS))
allgb = np.concatenate([gbar(g, 0.5, 0.7) for g in gals]); allgo = np.concatenate([g['lgo'] for g in gals])
ok = allgb > 0; allgb, allgo = allgb[ok], allgo[ok]
for lo, hi in zip(bins[:-1], bins[1:]):
    m = (np.log10(allgb) >= lo) & (np.log10(allgb) < hi)
    if m.sum() < 5: continue
    row = []
    for name, (f, _) in MODELS.items():
        p = results[("A", name)][1]
        row.append(f"{np.median(allgo[m] - np.log10(f(allgb[m], p))):+7.3f}")
    print(f"{(lo+hi)/2:+6.2f} (n={m.sum():4d}) " + " ".join(row))
