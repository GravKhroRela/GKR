# E 1275 — effet Volovik : borne SPARC sur un décalage transverse w des couches
# Loi : g_b = 12 a0 y (1 - K), g = g_b + 6 a0 y K ; décalage Doppler transverse (beta = pi/2) : noyau K_w (dossier 1273).
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
SP = "/home/claude/gkr/data/sparc"
A0_SI = 1.132e-10; KPC = 3.0857e19
A0 = A0_SI/(1e6/KPC)     # (km/s)^2 / kpc
out = []
def P(s): out.append(s); print(s, flush=True)

def sparc_table():
    tab = {}
    for ln in open(SP + "/SPARC_Lelli2016c.mrt").read().splitlines()[98:]:
        f = ln.split()
        if len(f) < 18 or ln.startswith("-"): continue
        tab[f[0]] = dict(inc=float(f[5]), Q=int(f[17]))
    return tab
def K_law(y): return np.sqrt(1+9*y*y) - 3*y
def K_w(y, w):
    if w <= 0: return K_law(y)
    def f(c):
        xi = c/3; E = np.sqrt(xi*xi+y*y); s = np.sqrt(max(1-c*c, 0.0)); A = w*s
        occ = 1.0 if E >= A else 1 - (2/np.pi)*np.arccos(E/A)
        return xi/E*occ
    pts = [min(3*np.sqrt(max(w*w-y*y, 0))*0.999, 0.999)] if w > y else []
    v, _ = quad(f, 0, 1, points=pts, limit=500, epsabs=1e-15, epsrel=1e-12); return v
def g_of_gb(x, Kf):   # x = g_b/a0 -> g/a0
    y = brentq(lambda y: 12*y*(1-Kf(y)) - x, 1e-12, 50.0, xtol=1e-16, rtol=1e-13)
    return x + 6*y*Kf(y)

tab = sparc_table()
GB, GO, NM = [], [], []
for n, info in tab.items():
    if info["Q"] > 2 or info["inc"] < 30: continue
    d = np.loadtxt(SP + "/rotmod/" + n + "_rotmod.dat")
    r, vo, ev, vg, vd, vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    gb = (vg*np.abs(vg) + 0.5*vd*np.abs(vd) + 0.7*vb*np.abs(vb))/r
    go = vo**2/r
    m = (gb > 0) & (vo > 0) & (ev/np.maximum(vo, 1e-9) < 0.10)
    GB += list(gb[m]/A0); GO += list(go[m]/A0); NM += [n]*int(m.sum())
GB, GO, NM = np.array(GB), np.array(GO), np.array(NM)
gl = np.array([g_of_gb(x, K_law) for x in GB])
res = np.log10(GO) - np.log10(gl)
P(f"SPARC : {len(GB)} points, {len(set(NM))} galaxies ; biais {res.mean():+.4f} dex, dispersion {res.std():.4f} dex ; g_b min = {GB.min():.2e} a0")

edges = 10**np.arange(-5.0, -1.79, 0.2)
P("Résidus à la loi par intervalle (moyenne des moyennes par galaxie ; erreur = dispersion entre galaxies / sqrt(N_gal)) :")
bins = []
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (GB >= lo) & (GB < hi)
    if m.sum() < 5: continue
    gals = sorted(set(NM[m]))
    mg = np.array([res[m & (NM == g)].mean() for g in gals])
    err = mg.std(ddof=1)/np.sqrt(len(gals)) if len(gals) > 2 else np.nan
    xc = np.sqrt(lo*hi)
    bins.append((xc, mg.mean(), err, int(m.sum()), len(gals)))
    P(f"   g_b/a0 ∈ [{lo:.1e}, {hi:.1e}[ : résidu {mg.mean():+.4f} ± {err:.4f} dex ({m.sum()} points, {len(gals)} galaxies)")

c = 299792.458
hyps = [("v/c, v = 600 km/s", 600/c), ("v/(3c), v = 600 km/s", 600/(3*c)), ("v/c, v = 50 km/s", 50/c), ("v/(3c), v = 50 km/s", 50/(3*c))]
P("Écart prédit log10(g_w/g_loi) aux centres des intervalles :")
for lab, w in hyps:
    pr = [np.log10(g_of_gb(xc, lambda y: K_w(y, w))/g_of_gb(xc, K_law)) for xc, *_ in bins]
    xs = 36*w*w
    P(f"   {lab} (w = {w:.3e}, seuil y = w <=> g_b ≈ 36 w² a0 = {xs:.2e} a0) : " + " ".join(f"[{b[0]:.1e}: {p:+.4f}]" for b, p in zip(bins, pr)))
    # test : écart prédit (ajouté au résidu de base nul) contre données
    z = max((p - b[1])/b[2] for b, p in zip(bins, pr) if b[0] < 1e-3 and np.isfinite(b[2]))
    mean_pred = np.mean([p for b, p in zip(bins, pr) if b[0] < 1e-4])
    P(f"      écart moyen prédit sous 1e-4 a0 : {mean_pred:+.4f} dex ; tension max (prédit - données)/σ sous 1e-3 a0 : {z:+.2f}")

# borne : plus grand w tel que (prédit - données)/σ <= 2 dans tous les intervalles sous 1e-3 a0
def zmax(w):
    return max((np.log10(g_of_gb(b[0], lambda y: K_w(y, w))/g_of_gb(b[0], K_law)) - b[1])/b[2] for b in bins if b[0] < 1e-3 and np.isfinite(b[2]))
ws = np.logspace(-4.5, -2.3, 23)
zs = [zmax(w) for w in ws]
P("tension max en fonction de w : " + " ".join(f"[{w:.1e}: {z:+.2f}]" for w, z in zip(ws, zs)))
k = next((i for i, z in enumerate(zs) if z > 2), None)
if k:
    wmax = brentq(lambda w: zmax(w) - 2, ws[k-1], ws[k], xtol=1e-8)
    P(f"borne (2σ) : w <= {wmax:.3e} ; soit v <= {wmax*c:.0f} km/s si w = v/c, v <= {3*wmax*c:.0f} km/s si w = v/(3c)")
txt = "\n".join(out)
open("/home/claude/dossiers/1275_effet_volovik/E/e1275_out.txt", "w").write(txt + "\n")
