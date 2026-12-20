# 1267 / V — v1 : équation de gap de Dirac (Kopnin–Sonin), phase polaire de 3He, phase A,
# identité « deux directions isotropes » <-> gap polaire |m.k|, identité PdB.
# Unités GKR réduites : coupure xi_m = 1/3, N(xi) = 3 xi (int_0^{1/3} N/xi = 1).
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

rng = np.random.default_rng(1267)
print("=== 1. Gap de Kopnin–Sonin sans source, N = 3 xi sur [0,1/3] ===")
xm = 1/3
def gapeq(y, lam):  # 1 = lam * int N/sqrt(xi^2+y^2)
    I = quad(lambda x: 3*x/np.sqrt(x*x+y*y), 0, xm)[0]
    return lam*I - 1
for lam in [1.01, 1.1, 1.5, 2.0]:
    y = brentq(gapeq, 1e-12, 5, args=(lam,))
    print(f"lam={lam:4.2f}  y0 num={y:.10f}  (lam^2-1)/(6 lam)={(lam**2-1)/(6*lam):.10f}  KS xi_m(lam^2-1)/(2lam)={xm*(lam**2-1)/(2*lam):.10f}")

print("\n=== 2. Rapport gap / Tc pres de lam -> 1 (KS : 2 ln 2) ===")
def tceq(T, lam):
    I = quad(lambda x: 3*x*np.tanh(x/(2*T))/x, 0, xm)[0]
    return lam*I - 1
for lam in [1.001, 1.01, 1.05]:
    Tc = brentq(tceq, 1e-9, 1.0, args=(lam,))
    y0 = (lam**2-1)/(6*lam)
    print(f"lam={lam}: Tc={Tc:.6e}, y0/Tc={y0/Tc:.5f}  (2 ln2={2*np.log(2):.5f}; BCS 1.764)")

print("\n=== 3. Densites d'etats de 3He (couplage faible, angulaire) ===")
# N(E)/N_F = < Re E / sqrt(E^2 - |Delta(k)|^2) > sur la sphere de Fermi, mu = cos theta uniforme
def dos(E, kind):
    # integrand en mu in [0,1] (symetrie), |Delta| = |mu| (polaire) ou sqrt(1-mu^2) (A)
    if kind == "polaire":
        f = lambda mu: E/np.sqrt(E*E-mu*mu) if E > mu else 0.0
        pts = [min(E, 1.0)]
    else:
        f = lambda mu: E/np.sqrt(E*E-(1-mu*mu)) if E*E > 1-mu*mu else 0.0
        pts = [np.sqrt(max(0.0, 1-E*E))]
    return quad(f, 0, 1, points=pts, limit=200)[0]
for E in [0.01, 0.05, 0.1, 0.3]:
    dp, da = dos(E, "polaire"), dos(E, "A")
    print(f"E/D0={E:5.2f}  polaire N/NF={dp:.5f}  (pi/2)E={np.pi/2*E:.5f} | A N/NF={da:.6f}  E^2={E*E:.6f}")

print("\n=== 4. Archimede : Delta=|n.m|/3 (GKR) et |Delta_pol(k)|=D0|m.k| ont la meme loi ===")
n = rng.normal(size=(400000, 3)); n /= np.linalg.norm(n, axis=1)[:, None]
m = np.array([0, 0, 1.0])
d = np.abs(n @ m)
h, _ = np.histogram(d, bins=10, range=(0, 1), density=True)
print("densite de |n.m| par dixieme (attendu 1) :", np.round(h, 3))
print("<|n.m|> =", d.mean().round(5), "(1/2 ; donne <Delta> = 1/6, a_0 = B/6)")
# meme chose avec m aussi isotrope (deux registres independants)
m2 = rng.normal(size=(400000, 3)); m2 /= np.linalg.norm(m2, axis=1)[:, None]
d2 = np.abs(np.sum(n*m2, axis=1))
print("deux directions isotropes : densite", np.round(np.histogram(d2, bins=5, range=(0,1), density=True)[0], 3))
# point de Weyl (phase A) : |Delta| = sin theta -> densite non uniforme, ~ x/sqrt(1-x^2)
dA = np.sqrt(1-d**2)
print("phase A, P(|Delta|<0.1) =", (dA < 0.1).mean().round(5), " vs polaire P(|Delta|<0.1) =", (d < 0.1).mean().round(5))

print("\n=== 5. Identite PdB : Dpar^2 = D0^2 + y^2, Dperp = y  =>  |Delta(k)|^2 = D0^2 cos^2 + y^2 ===")
th = rng.uniform(0, np.pi, 5); D0, y = 0.7, 0.23
lhs = (D0**2+y**2)*np.cos(th)**2 + y**2*np.sin(th)**2
rhs = D0**2*np.cos(th)**2 + y**2
print("ecart max :", np.max(np.abs(lhs-rhs)))

print("\n=== 6. Reponse a une source : N issu du polaire (p=1) vs phase A (p=2) ===")
# On prend la forme basse energie des DOS de 3He, coupee et normalisee au couplage critique
# (int N/xi = 1), et l'on resout y = s + y int N/sqrt(xi^2+y^2).
def make_N(kind, W=1/3):
    shape = (lambda x: x) if kind == "polaire" else (lambda x: x*x)
    Z = quad(lambda x: shape(x)/x, 0, W)[0]
    return (lambda x: shape(x)/Z), W
for kind in ["polaire", "A"]:
    N, W = make_N(kind)
    ss, yy = [], []
    for s in np.logspace(-9, -5, 5):
        F = lambda yv: yv - s - yv*quad(lambda x: N(x)/np.sqrt(x*x+yv*yv), 0, W, limit=200)[0]
        yv = brentq(F, s, 1.0)
        ss.append(s); yy.append(yv)
    sl = np.polyfit(np.log(ss), np.log(yy), 1)[0]
    print(f"{kind:8s}: pente d ln y / d ln s = {sl:.4f}  (attendu 1/2 polaire, ~1/3 a un log pres pour A)")

print("\n=== 7. Khronon : vitesse du mode scalaire (formule BPS) avec beta=0, lam_kh = a/(1-2a) ===")
for a in [1e-7, 3e-6, 5e-6, 1e-2, 0.1]:
    b = 0.0; L = a/(1-2*a)
    cs2 = (b+L)*(2-a)/(a*(1-b)*(2+b+3*L))
    print(f"alpha={a:g}: c_s^2/c^2 = {cs2:.15f}")
