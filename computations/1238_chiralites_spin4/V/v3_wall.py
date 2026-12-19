"""1238 / V - Q3, Q4: what a chiral reading can and cannot do for the wall.
(a) chiral (isoclinic) rotation of the rotor frame relative to the slices = tilt of the home axis: response becomes
    anisotropic and non-critical, F''(0) = lam sin^2(beta) + (1 - lam) along the tilt -> bound on beta from criticality.
(b) the 'home-sign' partners P_N / P_S (z -> -z, an L<->R reflection): same law; a path between them through zero norm
    has a Newtonian core (F''(0) = 1 - |s|).
(c) independent recomputation of the v27 coexistence wall: tension, width, Laplace pressure.
(d) energetic no-go numbers: mismatch sigma*^2 rhobar + field cost, with the 1234 field costs.
"""
import sys
sys.dont_write_bytecode = True
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from lib1238 import Gtilde

out = []
P = lambda *a: out.append(" ".join(str(x) for x in a))


def e_shell(y_vec4, D, ehat):
    """min over |S| = D of 1/2 |Y - S|^2 with Y = y + D ehat (R^4) : 1/2 (|Y| - D)^2"""
    Y = y_vec4 + D * ehat
    return 0.5 * (np.linalg.norm(Y) - D)**2


def F_bundle(y_vec4, ehat, lam=1.0, s=1.0):
    """F = y^2/2 + lam * <e_D - y^2/2>, shells uniform on [0, |s|/3] with unit total weight (all norms scaled by |s|),
    home axis sign(s) * ehat"""
    y2 = y_vec4 @ y_vec4
    if s == 0:
        return 0.5 * y2
    smax = abs(s) / 3
    f = lambda D: e_shell(y_vec4, D, np.sign(s) * ehat) - 0.5 * y2
    return 0.5 * y2 + lam * (3 / abs(s)) * quad(f, 0, smax, epsabs=1e-17, epsrel=1e-12, limit=200)[0]


e4 = np.array([0, 0, 0, 1.0])
P("(a) chiral rotation of the rotor frame by beta tilts the home axis into the slice")
y0 = 0.05
P(f"    check: untilted bundle F(y)/[y^2/2 + Gtilde(y)] at y = {y0}: {F_bundle(np.array([y0,0,0,0]), e4) / (0.5*y0**2 + Gtilde(y0)):.10f}")
for beta in (0.0, 0.003, 0.01, 0.05, 0.3):
    eh = np.array([np.sin(beta), 0, 0, np.cos(beta)])
    res = []
    for yd in (np.array([1, 0, 0, 0.]), np.array([0, 1, 0, 0.])):
        ys = 1e-6
        res.append(2 * F_bundle(ys * yd, eh) / ys**2)
    P(f"    beta = {beta:6.3f} rad: F''(0) along tilt = {res[0]:.4e} (sin^2 beta = {np.sin(beta)**2:.4e}), across = {res[1]:.1e} (~0)")
P("    criticality (eps_G < 1.3e-4, i.e. F''(0) < 6.5e-5) => |beta| < 8e-3 rad: the clock locks L and R to the diagonal;")
P("    at y = 0 the tilt costs nothing (every rotor sits at its home): the L/R freedom is visible only in the response.")

P("(b) home-sign partners: z -> -z (orientation reversal of R^4 = L<->R exchange)")
for y in (1e-3, 0.1, 1.0):
    yv = np.array([y, 0, 0, 0.])
    P(f"    y = {y:6.3f}: F(north home) = {F_bundle(yv, e4, s=1):.10e}  F(south home) = {F_bundle(yv, e4, s=-1):.10e}")
P("    path s: 1 -> 0 -> -1, all norms scaled by |s| (a rotor flips its home only through zero norm, Delta = |n.m|/3 -> 0):")
P("    F_s(y) = s^2 F_1(y/|s|) ; ratio F_s / (y^2/2) (1 = Newtonian, blocked-equivalent):")
for s_ in (1.0, 0.3, 0.1, 0.03, 0.0):
    r = [F_bundle(np.array([yy,0,0,0.]), e4, s=s_) / (0.5*yy**2) for yy in (0.01, 0.1)]
    chk = (s_**2 * (0.5*(0.1/max(s_,1e-300))**2 + Gtilde(0.1/s_))) / F_bundle(np.array([0.1,0,0,0.]), e4, s=s_) if s_ > 0 else 1.0
    P(f"      s = {s_:4.2f}: y=0.01 -> {r[0]:.4f} ; y=0.1 -> {r[1]:.4f}   (scaling identity check {chk:.10f})")
P("    => P_N and P_S are exact partners (same law) but both are POLARISED; a wall between them has a Newtonian core.")

# ------------------------------------------------------------------ (c) coexistence wall (wall units: K_u = 1, PI0 = 1)
P("(c) v27 coexistence wall, independent recomputation (u-metric K_u/2 u'^2, lam = sin^2(pi u/2), W = lam/(1+lam) - lam/2)")
W = lambda lam: lam / (1 + lam) - lam / 2
lam_u = lambda u: np.sin(np.pi * u / 2)**2
sig = quad(lambda u: np.sqrt(2 * W(lam_u(u))), 0, 1, epsabs=1e-13)[0]
# profile: x(u) = int du / sqrt(2 W)
x_of = lambda u: quad(lambda t: 1 / np.sqrt(2 * W(lam_u(t))), 0.5, u, epsabs=1e-12, limit=200)[0]
u10 = brentq(lambda u: lam_u(u) - 0.1, 1e-6, 0.999999)
u90 = brentq(lambda u: lam_u(u) - 0.9, 1e-6, 0.999999)
width = abs(x_of(u90) - x_of(u10))
ELL = 349.0
P(f"    tension sigma_c = {sig:.4f} PI0 ell = {sig*ELL:.1f} PI0 kpc ; 10-90% width (in lambda) = {width:.3f} ell = {width*ELL:.0f} kpc")
P("    Laplace pressure 2 sigma_c / R : " + " ; ".join(f"R={R}: {2*sig*ELL/R:.2f}" for R in (200, 300, 400, 500, 700)) + " PI0")

# ------------------------------------------------------------------ (d) energetic no-go numbers
P("(d) degeneracy at the wall (labelled charge 0 beyond r_ex) vs non-polarisable fond")
s2rb = 1 / 25.1
cdeg = {200: 3.671, 250: 1.787, 300: 1.118, 400: 0.694, 500: 0.579, 700: 0.521}   # 1234 V, v2_trackD_out.txt
P(f"    sigma*^2 rhobar = PI0/25.1 = {s2rb:.4f} PI0 ; allowed uniform gain c < PI0/2 - sigma*^2 rhobar = {0.5 - s2rb:.3f} PI0")
for R, cd in cdeg.items():
    P(f"    R = {R} kpc: needed c_deg = {cd:.3f} PI0 (1234) ; mismatch c_deg - 0.460 = {cd - (0.5 - s2rb):.3f} PI0 = sigma*^2 rhobar + field {cd - 0.5:.3f}"
      f" ; + Laplace {2*sig*ELL/R:.2f}")
P("    any L<->R construction leaves these numbers unchanged: penalty, latent heat and field cost are Spin(5) scalars.")

open(__file__.replace('.py', '_out.txt'), 'w').write("\n".join(out) + "\n")
print("\n".join(out))
