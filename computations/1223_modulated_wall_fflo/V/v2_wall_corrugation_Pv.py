"""1223 / V - Q1 part 2: the only nonlocal channel at FIXED charge (beyond r_ex): the vacuum polarisation P_v.
Full stage-II energy: U_lam(|X|)/4piG with X = lam q + Q_v, div Q_v = 0 (n_vac = 0 in a bounded domain), Q_v = 0 where lam = 0.
Small-field form (q/a0 <= 0.05): U_lam(|X|) = C(lam)|X|^2/2, C = (2 - lam)/lam  (checked in v1(c)).
Planar wall lam0(x), x = r (q(x) = G N / x^2 along x). Background X0 = lam0 q x^ is curl-free: Q_v = 0, as in 1216.
Corrugation lam = lam0(x - zeta cos ky). With Q_v = curl(psi z^), psi = phi(x) sin ky, the relaxation gain per area is
    E_P(k) = (1/4piG) int q k zeta lam0' phi / 4,   (C phi')' - C k^2 phi = q k zeta lam0',  phi = 0 where lam = 0.
Gradient cost: gamma_K k^2 zeta^2 / 4, gamma_K = int K_u u0'^2 dx.  Local (k-independent) term:
    E_loc = -(zeta^2/4) int (d_x U_lam)|_lam lam0' dx  (gradient of the inward force across the wall; planar, no curvature).
E2(k) - E2(0) = gamma_K k^2 zeta^2/4 + E_P(k).  A finite-k minimum below E2(0) needs gamma_K < gamma_P := -4 E_P/(k^2 zeta^2)|_(k->0).
Also checked: sharp walls (w -> 0) give E_P -> 0 (q curl-free and orthogonal to divergence-free fields in lam = 1).
"""
import numpy as np
from scipy.linalg import solve_banded
from lib1223 import *

out = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

N = n_mw()

def profile(x, r0, w):
    t = np.clip((x - r0) / w, 0, 1)
    s = t**3 * (10 - 15 * t + 6 * t**2)
    u = 1 - s
    up = -30 * t**2 * (1 - t)**2 / w
    lam = np.sin(np.pi * u / 2)**2
    lamp = (np.pi / 2) * np.sin(np.pi * u) * up
    return lam, lamp, u, up

def E_P(k, r0, w, n=6000, zeta=1.0):
    x0 = max(r0 - 6.0 / k, 0.5 * r0 if k * r0 < 6 else r0 - 6.0 / k)
    x0 = max(x0, 1.0)
    x = np.linspace(x0, r0 + w, n)
    h = x[1] - x[0]
    lam, lamp, u, up = profile(x, r0, w)
    lamc = np.clip(lam, 1e-12, 1)
    q = np.where(x >= REX, G * N / x**2, G * N / REX**2)     # field of the labelled charge (all of it inside r_ex)
    xm = 0.5 * (x[1:] + x[:-1]); lm = np.clip(profile(xm, r0, w)[0], 1e-12, 1)
    Cm = (2 - lm) / lm; Cn = (2 - lamc) / lamc
    # unknowns phi_1..phi_{n-2}; phi_0 = phi_{n-1} = 0 (Dirichlet: far inside, and lam = 0 at r0 + w)
    m = n - 2
    ab = np.zeros((3, m))
    ab[0, 1:] = Cm[1:m] / h**2
    ab[1, :] = -(Cm[:m] + Cm[1:m + 1]) / h**2 - Cn[1:-1] * k**2
    ab[2, :-1] = Cm[1:m] / h**2
    rhs = q[1:-1] * k * zeta * lamp[1:-1]
    phi = np.zeros(n); phi[1:-1] = solve_banded((1, 1), ab, rhs)
    EP = np.trapezoid(q * k * zeta * lamp * phi, x) / (4 * FOURPIG)
    gK = np.trapezoid(KU * up**2, x)
    # local term: U(lam, x) = Pi(lam) + [lam U1(q) + lam(1-lam) q^2/2]/4piG ; d_x U_lam at fixed lam
    Ul = lambda l, qq: dPi(l) + (U1(qq) + (1 - 2 * l) * qq**2 / 2) / FOURPIG
    dq = 1e-6 * q
    dUdx = (Ul(lam, q + dq) - Ul(lam, q - dq)) / (2 * dq) * np.gradient(q, x)
    Eloc = -(zeta**2 / 4) * np.trapezoid(dUdx * lamp, x)
    return EP, gK, Eloc

p("Units: E per area per zeta^2 in Pi0/kpc ; gamma in Pi0 kpc.  MW, N = %.3e Msun, r_ex = %.0f kpc" % (N, REX))
p(" r0    w    R_h | gamma_K  gamma_P(k->0)  ratio | E_P(k)/zeta^2 at k = 1/w, 3/w, 10/w   | min_k[E2(k)-E2(0)] at k*  | l* = k* R_h | E_loc")
rows = []
for r0 in [180.0, 250.0]:
    for w in [25.0, 100.0, 300.0, 600.0]:
        Rh = r0 + w / 2
        ks = np.geomspace(1e-3 / w, 100 / w, 50)
        EPs, gK, Eloc = [], None, None
        for k in ks:
            EP, gK, Eloc = E_P(k, r0, w)
            EPs.append(EP)
        EPs = np.array(EPs)
        gP = -4 * EPs[0] / ks[0]**2
        E2 = gK * ks**2 / 4 + EPs
        j = np.argmin(E2)
        e3 = [E_P(c / w, r0, w)[0] for c in (1, 3, 10)]
        kstar = ks[j] if E2[j] < 0 else 0.0
        p(f" {r0:3.0f} {w:5.0f} {Rh:5.0f} | {gK/PI0:7.3f}  {gP/PI0:10.4f}  {gP/gK:7.4f} | "
          + "  ".join(f"{e/PI0:+.2e}" for e in e3)
          + f" | {E2[j]/PI0:+.2e} at {kstar:.3e} | {kstar*Rh:6.2f} | {Eloc/PI0:+.2e}")
        rows.append((r0, w, gK, gP))
# sharp-wall limit
p("\nSharp-wall limit (r0 = 180): gamma_P / gamma_K and E_P(k = 0.05)/zeta^2 for w -> 0")
for w in [25.0, 5.0, 1.0, 0.2]:
    EP, gK, _ = E_P(0.05, 180.0, w, n=20000)
    EP2, _, _ = E_P(1e-3, 180.0, w, n=20000)
    p(f"   w = {w:5.1f} kpc : E_P(0.05) = {EP/PI0:+.3e}  gamma_P/gamma_K = {-4*EP2/1e-6/gK:.3e}")
p("\nScaling check gamma_P ~ q^2 w / 4piG x O(1): coefficient c = gamma_P / (q(R_h)^2 w / 4piG):")
for r0, w, gK, gP in rows:
    Rh = r0 + w / 2; q = G * N / Rh**2
    p(f"   r0 = {r0:.0f}, w = {w:.0f}: c = {gP/(q**2*w/FOURPIG):.3f}")
open(__file__.replace(".py", "_out.txt"), "w").write("\n".join(out) + "\n")
