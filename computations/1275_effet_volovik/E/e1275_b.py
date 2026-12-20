# E 1275 (suite) — relation d'accélération radiale de lentille KiDS-1000 (Brouwer et al. 2021, galaxies isolées)
# g_obs = 4 G ESD_t/(1+K) (approximation de Brouwer et al.) ; covariance complète / produit des biais ; x = g_bar.
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
D = "/home/claude/gkr/data/astro/content/06_lensing_brouwer_mistele/brouwer/"
A0 = 1.132e-10
G = 4.30091e-3          # pc (km/s)^2 / M_sun
U = 1e6/3.0857e16       # (km/s)^2/pc -> m/s^2
out = []
def P(s): out.append(s); print(s, flush=True)
def K_law(y): return np.sqrt(1+9*y*y) - 3*y
def K_w(y, w):
    if w <= 0: return K_law(y)
    def f(c):
        xi = c/3; E = np.sqrt(xi*xi+y*y); s = np.sqrt(max(1-c*c, 0.0)); A = w*s
        occ = 1.0 if E >= A else 1 - (2/np.pi)*np.arccos(E/A)
        return xi/E*occ
    pts = [min(3*np.sqrt(max(w*w-y*y, 0))*0.999, 0.999)] if w > y else []
    v, _ = quad(f, 0, 1, points=pts, limit=500, epsabs=1e-15, epsrel=1e-12); return v
def g_of_gb(x, Kf):
    y = brentq(lambda y: 12*y*(1-Kf(y)) - x, 1e-12, 50.0, xtol=1e-16, rtol=1e-13)
    return x + 6*y*Kf(y)
for lab, fdat, fcov in [("sans gaz chaud", "Fig-4-5-C1_RAR-KiDS-isolated_Nobins.txt", "Fig-4-5-C1_RAR-KiDS-isolated_covmatrix.txt"),
                        ("avec gaz chaud", "Fig-4_RAR-KiDS-isolated_hotgas_Nobins.txt", "Fig-4_RAR-KiDS-isolated_hotgas_covmatrix.txt")]:
    d = np.loadtxt(D + fdat)
    gbar, esd, err, bias = d[:, 0], d[:, 1], d[:, 3], d[:, 4]
    gobs = 4*G*esd/bias*U
    c = np.loadtxt(D + fcov)
    n = len(gbar)
    C = (c[:, 4]/c[:, 6]).reshape(n, n)*(4*G*U)**2
    Ci = np.linalg.inv(C)
    x = gbar/A0
    glaw = np.array([g_of_gb(v, K_law) for v in x])*A0
    r = gobs - glaw
    chi_law = r @ Ci @ r
    P(f"KiDS isolées ({lab}) : g_bar de {x.min():.2e} à {x.max():.2e} a0 ; chi2(loi) = {chi_law:.2f} pour {n} points")
    P("   rapport g_obs/g_loi : " + " ".join(f"[{v:.1e}: {a:.3f}±{e:.3f}]" for v, a, e in zip(x, gobs/glaw, np.sqrt(np.diag(C))/glaw)))
    cl = 299792.458
    for hl, w in [("v/c, 600 km/s", 600/cl), ("v/(3c), 600 km/s", 600/(3*cl)), ("v/c, 50 km/s", 50/cl), ("v/(3c), 50 km/s", 50/(3*cl))]:
        gw = np.array([g_of_gb(v, lambda y: K_w(y, w)) for v in x])*A0
        rw = gobs - gw
        P(f"   {hl} (w = {w:.2e}, seuil 36 w² a0 = {36*w*w:.1e}) : chi2 = {rw @ Ci @ rw:.2f} (Δchi2 = {rw @ Ci @ rw - chi_law:+.2f}) ; g_w/g_loi au point le plus faible = {gw[0]/glaw[0]:.3f}")
    # borne : Δchi2 = 4
    def dchi(w):
        gw = np.array([g_of_gb(v, lambda y: K_w(y, w)) for v in x])*A0
        rw = gobs - gw; return rw @ Ci @ rw - chi_law
    ws = np.logspace(-4, -1.7, 24); dc = [dchi(w) for w in ws]
    P("   Δchi2(w) : " + " ".join(f"[{w:.1e}: {v:+.1f}]" for w, v in zip(ws, dc)))
    k = next((i for i, v in enumerate(dc) if v > 4), None)
    if k:
        wm = brentq(lambda w: dchi(w) - 4, ws[k-1], ws[k], xtol=1e-9)
        P(f"   borne Δchi2 <= 4 : w <= {wm:.3e} ; v <= {wm*cl:.0f} km/s (w = v/c), v <= {3*wm*cl:.0f} km/s (w = v/3c)")
open("/home/claude/dossiers/1275_effet_volovik/E/e1275_b_out.txt", "w").write("\n".join(out) + "\n")
