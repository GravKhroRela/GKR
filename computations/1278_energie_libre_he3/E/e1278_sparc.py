# E 1278 — Q5 : la famille W (densité polaire coupée à W Delta_e) et la famille L (couplage faible) contre SPARC
import numpy as np
from scipy.integrate import quad
SP = "/home/claude/gkr/data/sparc"
OUT = "/home/claude/dossiers/1278_energie_libre_he3/E/e1278_sparc_out.txt"
A0 = 1.132e-10/(1e6/3.0857e19)
out = []
def P(s=""):
    out.append(str(s)); print(s, flush=True)

tab = {}
for ln in open(SP + "/SPARC_Lelli2016c.mrt").read().splitlines()[98:]:
    f = ln.split()
    if len(f) < 18 or ln.startswith("-"): continue
    tab[f[0]] = dict(inc=float(f[5]), Q=int(f[17]))
GB, GO, NM = [], [], []
for n, info in tab.items():
    if info["Q"] > 2 or info["inc"] < 30: continue
    d = np.loadtxt(SP + "/rotmod/" + n + "_rotmod.dat")
    r, vo, ev, vg, vd, vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    gb = (vg*np.abs(vg) + 0.5*vd*np.abs(vd) + 0.7*vb*np.abs(vb))/r
    m = (gb > 0) & (vo > 0) & (ev/np.maximum(vo, 1e-9) < 0.10)
    GB += list(gb[m]/A0); GO += list((vo**2/r)[m]/A0); NM += [n]*int(m.sum())
GB, GO, NM = np.array(GB), np.array(GO), np.array(NM)
P(f"SPARC : {len(GB)} points, {len(set(NM))} galaxies ; g_b/a0 de {GB.min():.2e} à {GB.max():.2e}")

Zt = lambda W: W*np.arcsin(1/W) + np.arccosh(W)
def K_W(y, W):
    Z = Zt(W); D = np.pi/(6*Z); v = 3*(np.sqrt(D*D + y*y) - y)
    if W > 1:
        v += quad(lambda x: np.arcsin(1/x)*x/np.sqrt(x*x + (y/D)**2), 1, W, limit=400, epsrel=1e-12)[0]/Z
    return v
def K_L(y, L):
    t = y/(np.pi/(6*(L + 1))); return (L + 1 - 0.5*np.log1p(t*t) - t*np.arctan(1/t))/(L + 1)
ys = np.logspace(-4.5, 2.5, 700)
def table(Kf):
    K = np.array([Kf(y) for y in ys]); gb = 12*ys*(1 - K); g = gb + 6*ys*K
    return np.log(gb), np.log(g)
def predictor(Kf):
    lx, lg = table(Kf)
    assert np.all(np.diff(lx) > 0)
    return lambda x: np.exp(np.interp(np.log(x), lx, lg))

edges = 10**np.arange(-5.0, np.log10(GB.max()) + 0.2, 0.2)
def chi2(pred, s):
    res = np.log10(GO) - np.log10(pred(s*GB)); c = 0.0; nb = 0
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (GB >= lo) & (GB < hi)
        gals = sorted(set(NM[m]))
        if len(gals) < 3: continue
        mg = np.array([res[m & (NM == g)].mean() for g in gals])
        c += (mg.mean()/(mg.std(ddof=1)/np.sqrt(len(gals))))**2; nb += 1
    return c, nb
S = np.linspace(0.6, 1.5, 91)
def best(pred):
    cs = [chi2(pred, s)[0] for s in S]; i = int(np.argmin(cs)); return cs[i], S[i], chi2(pred, 1.0)[0]
p1 = predictor(lambda y: np.sqrt(1 + 9*y*y) - 3*y)
c1, s1, c1f = best(p1); nb = chi2(p1, 1.0)[1]
P(f"GKR (W = 1) : chi² = {c1:.2f} pour {nb} intervalles, échelle des masses s = {s1:.3f} ; à s = 1 : chi² = {c1f:.2f}")
P("Famille W (densité polaire coupée à W Delta_e) :")
for W in [1.05, 1.1, 1.2, 1.3, 1.5, 2.0, 3.0, 5.0, 10.0]:
    c, s, cf = best(predictor(lambda y: K_W(y, W)))
    xs = np.array([1e-3, 1e-1, 1, 10])
    dev = np.log10(predictor(lambda y: K_W(y, W))(xs)/p1(xs))
    P(f"   W={W:5.2f} : chi² = {c:7.2f} (s = {s:.3f}) Δchi² = {c - c1:+7.2f} ; à s = 1 : Δchi² = {cf - c1f:+7.2f} ; écart à la loi [dex] à g_b/a0 = 1e-3, 0.1, 1, 10 : " + " ".join(f"{v:+.4f}" for v in dev))
P("Famille L (couplage faible standard, coupure en epsilon) :")
for L in [2.0, 3.0, 4.0, 6.0, 8.0]:
    c, s, cf = best(predictor(lambda y: K_L(y, L)))
    P(f"   L={L:4.1f} : chi² = {c:7.2f} (s = {s:.3f}) Δchi² = {c - c1:+7.2f} ; à s = 1 : Δchi² = {cf - c1f:+7.2f}")
# borne fine sur W (Δchi² = 4, s libre)
Wg = np.linspace(1.0, 3.0, 41)
dc = [best(predictor(lambda y: K_W(y, W)))[0] - c1 if W > 1 else 0.0 for W in Wg]
P("Δchi²(W), s libre : " + " ".join(f"{W:.2f}:{v:+.2f}" for W, v in zip(Wg, dc)))
open(OUT, "w").write("\n".join(out) + "\n")
