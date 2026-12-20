# V 1278 -- Q5 : famille W (polaire tronquee a W*Delta_e) contre SPARC
import numpy as np, glob, os
from scipy import optimize
OUT = '/home/claude/dossiers/1278_energie_libre_he3/V/v1278_q5.txt'
lines = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); lines.append(s)
A0 = 3.493e3                      # (km/s)^2/kpc  (= 1.132e-10 m/s^2)
KPC = 1.0/3.0857e19*1e6           # (km/s)^2/kpc -> m/s^2 : 1 (km/s)^2/kpc = 3.2408e-14 m/s^2
CONV = 1e6/3.0857e19
# ---------- donnees ----------
mrt = open('/home/claude/gkr/data/sparc/SPARC_Lelli2016c.mrt').read().splitlines()
sel = []
for ln in mrt[98:]:
    f = ln.split()
    if len(f) < 18: continue
    name, inc, Q = f[0], float(f[5]), int(f[17])
    if Q <= 2 and inc >= 30: sel.append(name)
gal = {}
for name in sel:
    d = np.loadtxt(f'/home/claude/gkr/data/sparc/rotmod/{name}_rotmod.dat', comments='#')
    d = np.atleast_2d(d)
    r, V, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    m = (r > 0) & (V > 0) & (eV/V < 0.1)
    gb = (Vg*np.abs(Vg) + 0.5*Vd*np.abs(Vd) + 0.7*Vb*np.abs(Vb))/r
    gobs = V**2/r
    m &= gb > 0
    if m.sum() == 0: continue
    gal[name] = (gb[m]/A0, gobs[m]/A0)   # en unites de a0
P(f'galaxies Q<=2, i>=30 : {len(sel)} ; avec points retenus : {len(gal)} ; points : {sum(len(v[0]) for v in gal.values())}')

# ---------- loi famille W (unites a0 ; B = 2 rho(0) a0 = 6 a0, a_prof = a0) ----------
def S(W): return W*np.arcsin(1/W) + np.arccosh(W)
def K_W(y, W):
    c = 1/S(W); D = np.pi/(6*S(W)); t2 = W*W*D*D
    asz = -np.pi/2 + 2*np.arcsin(y*np.sqrt(max(t2-D*D, 0)/(t2*(y*y+D*D))))
    Iup = 2*np.log(np.sqrt(t2+y*y)+np.sqrt(max(t2-D*D, 0))) + (y/D)*asz
    Ilow = np.log(D*D+y*y) - (y/D)*np.pi/2
    return (c/D)*(-np.pi*y/2 + np.arcsin(1/W)*np.sqrt(t2+y*y) + D/2*(Iup-Ilow))
K_W = np.vectorize(K_W)
B = 6.0
ygrid = np.logspace(-7, 5, 4000)
_cache = {}
def law(W):
    if W in _cache: return _cache[W]
    K = K_W(ygrid, W)
    gb = 2*B*ygrid*(1-K); q = B*ygrid*K
    assert np.all(np.diff(gb) > 0)
    _cache[W] = (np.log(gb), np.log(q)); return _cache[W]
def gpred(gb, W):
    lg, lq = law(W)
    return gb + np.exp(np.interp(np.log(gb), lg, lq))
# controle : W=1 == loi GKR fermee (g_b = 2By(1-K), K = sqrt(1+9y^2)-3y)
yt = np.array([1e-4, 1e-2, 0.3, 10.])
Kg = np.sqrt(1+9*yt**2)-3*yt
P('controle W=1 : max|g_pred - g_GKR|/g_GKR =', np.max(np.abs(gpred(2*B*yt*(1-Kg), 1.0) - (2*B*yt*(1-Kg)+B*yt*Kg))/(2*B*yt*(1-Kg)+B*yt*Kg)))

# ---------- residus par intervalle ----------
def chi2(W, s, width=0.25, lo=None, retbins=False):
    rows = []
    for name, (gb, go) in gal.items():
        res = np.log10(go) - np.log10(gpred(s*gb, W))
        rows.append((np.log10(gb), res))
    allx = np.concatenate([x for x, _ in rows])
    edges = np.arange(np.floor(allx.min()/width)*width, allx.max()+width, width)
    c2 = 0; nb = 0; out = []
    for a, b in zip(edges[:-1], edges[1:]):
        means = [r[(x >= a) & (x < b)].mean() for x, r in rows if np.any((x >= a) & (x < b))]
        if len(means) < 3: continue
        mu = np.mean(means); e = np.std(means, ddof=1)/np.sqrt(len(means))
        c2 += (mu/e)**2; nb += 1; out.append((a, b, len(means), mu, e))
    return (c2, nb, out) if retbins else (c2, nb)
def best_s(W, **k):
    r = optimize.minimize_scalar(lambda s: chi2(W, s, **k)[0], bounds=(0.3, 2.0), method='bounded', options={'xatol': 1e-5})
    return r.x, r.fun
Ws = [1.0, 1.02, 1.05, 1.1, 1.15, 1.2, 1.3, 1.4, 1.5, 1.7, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0]
for width in [0.25, 0.2, 0.3]:
    P(f'\n--- largeur des intervalles {width} dex (en log10 g_b observe, non mis a l echelle) ---')
    P(' W      s_best   chi2(s_best)  nbins   chi2(s=1)  | frac couches>De  frac etats>De  L_eq=S-1')
    res = []
    for W in Ws:
        s, c = best_s(W, width=width); c1, nb = chi2(W, 1.0, width=width)
        cW = 1/S(W); fr = 1 - cW*np.pi/2
        fN = 1 - (np.pi/4)/((W*W/2)*np.arcsin(1/W) + np.sqrt(W*W-1)/2)
        res.append((W, s, c, c1))
        P(f'{W:5.2f}  {s:8.4f}  {c:10.3f}  {nb:4d}  {c1:10.3f}   | {fr:8.4f}  {fN:8.4f}  {S(W)-1:8.4f}')
    res = np.array(res)
    for col, lab in [(2, 's libre'), (3, 's = 1')]:
        cmin = res[:, col].min(); Wmin = res[np.argmin(res[:, col]), 0]
        # borne : Delta chi2 = 4 au-dessus du minimum (W>=1), par interpolation puis bissection
        f = lambda W: ((best_s(W, width=width)[1]) if col == 2 else chi2(W, 1.0, width=width)[0]) - cmin - 4
        above = [w for w, c in zip(res[:, 0], res[:, col]) if c - cmin > 4 and w > Wmin]
        if above:
            hi = above[0]; lo_ = max([w for w in res[:, 0] if w < hi])
            Wb = optimize.brentq(f, lo_, hi, xtol=1e-4)
            Sb = S(Wb); fr = 1 - np.pi/(2*Sb); fN = 1 - (np.pi/4)/((Wb*Wb/2)*np.arcsin(1/Wb) + np.sqrt(Wb*Wb-1)/2)
            sb = best_s(Wb, width=width)[0] if col == 2 else 1.0
            P(f'[{lab}] chi2_min={cmin:.3f} a W={Wmin} ; borne W < {Wb:.4f} (Delta chi2=4, s={sb:.4f}) ; frac couches={fr:.4f}, frac etats={fN:.4f}, L_eq=S-1={Sb-1:.4f}, ln(2W)={np.log(2*Wb):.4f}')
        else:
            P(f'[{lab}] chi2_min={cmin:.3f} a W={Wmin} ; pas de borne dans la grille')
# dependance au facteur d'echelle : chi2(W) a s fixe pour plusieurs s
P('\n--- borne a s fixe (largeur 0.25) ---')
for s in [0.8, 0.9, 1.0, 1.1, 1.2]:
    cs = np.array([chi2(W, s)[0] for W in Ws]); i = np.argmin(cs)
    cmin = cs[i]; Wmin = Ws[i]
    above = [w for w, c in zip(Ws, cs) if c - cmin > 4 and w > Wmin]
    if above:
        hi = above[0]; lo_ = max([w for w in Ws if w < hi])
        Wb = optimize.brentq(lambda W: chi2(W, s)[0]-cmin-4, lo_, hi, xtol=1e-4)
        P(f's={s}: chi2_min={cmin:.2f} a W={Wmin}, borne W<{Wb:.3f}')
    else:
        P(f's={s}: chi2_min={cmin:.2f} a W={Wmin}, pas de borne dans la grille (chi2(W=10)-min = {cs[-1]-cmin:.2f})')
# detail des intervalles pour W=1 au s optimal
s1, c = best_s(1.0)
c2, nb, out = chi2(1.0, s1, retbins=True)
P(f'\nW=1, s={s1:.4f} : chi2={c2:.3f} sur {nb} intervalles ; detail (log10 g_b/a0 bas, haut, N_gal, residu moyen [dex], erreur) :')
for a, b, n, mu, e in out:
    P(f'  [{a:+.2f},{b:+.2f}]  N={n:3d}  {mu:+.4f} +- {e:.4f}  ({mu/e:+.2f} sigma)')
open(OUT, 'w').write('\n'.join(lines)+'\n')
