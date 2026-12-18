"""1218 / V - Q2. Phase locking L_TPsi = (c^2 lC^2 gamma/2) |(n.d + i Q_T/lC) Psi|^2 across the wall.

(i)  Dispersion with the article's Hamilton equations (Z = 1+gamma, W = gamma Q_T), c = lC = 1:
       (1+gamma) w^2 - 2 gamma Q w + gamma Q^2 - k^2 - 1 + 2V = 0,  V = varpi + sig*^2 W[lam]
     -> eps = w - 1 = [k^2 - 2V - gamma d^2] / (2 (1 - gamma d)) + O(eps^2),  d = Q - 1 (clock-rate mismatch)
(ii) In T = t gauge with a static clock, Q_T = (1/N)(1 - n^2/2): the gravitational part of Q_T is exactly the lapse,
     so n.d = N^-1 d_t and the mismatch m = lC (n.d theta + Q_T/lC) = -(mu/mc^2)/N + v_ae.v_c/c^2 - n^2/2.
     L_TPsi does not contain u: no direct force on the wall. Indirect: (a) force on the charge, (b) feedback on the clock.
"""
import numpy as np
from lib1218 import *

g = GAMMA
print("(i) dispersion check: exact root vs approximation (units mc^2)")
for d, V, k2 in [(0.0, -1e-6, 1e-6), (1e-7, -1e-6, 1e-6), (1e-9, -7e-7, 0.0), (0.5, -1e-6, 1e-6)]:
    Q = 1 + d
    a, b, cc = 1 + g, -2 * g * Q, g * Q**2 - k2 - 1 + 2 * V
    w = (-b + np.sqrt(b * b - 4 * a * cc)) / (2 * a)
    approx = (k2 - 2 * V - g * d * d) / (2 * (1 - g * d))
    print(f"   d={d:7.1e} V={V:8.1e} k2={k2:6.1e}:  eps exact={w-1:+.6e}  approx={approx:+.6e}  gamma-part of eps = {(w-1)-(k2-2*V)/2:+.3e}")

print("\n(ii) Milky Way wall, clock-rate quantities")
mu_nr = -(SIGS**2 + (200e3)**2) / c**2              # generous |mu|/mc^2 (latent heat step + binding)
print(f"   |mu|/mc^2 (generous) = {abs(mu_nr):.2e};  sig*^2/c^2 = {SIGS**2/c**2:.2e}")
for (r0, w) in [(180, 25), (180, 600), (250, 600)]:
    r = np.linspace(r0, r0 + w, 4000)
    gtot = gb(r) + G * NLAB / r**2
    dPhi = np.trapezoid(gtot, r) * 1e6 / c**2       # (km/s)^2 -> (m/s)^2
    Rh = r0 + w / 2
    n_r = 0.5 * H0 * Rh * kpc / c                    # relaxed tilt |n| ~ (H/2c) r inside (outer edge bound)
    dQ_tilt = n_r**2 / 2
    vc = 0.12 * 174e3                                # cold charge: sigma_p < 0.12 V_c
    m_cross = n_r * vc / c
    # charge density at the wall: law edge S = 20.7 Pi0 (1216) -> rho c^2 = 20.7 Pi0 (c/sig*)^2 (upper bound for the wall)
    rhoc2 = 20.7 * (c / SIGS)**2                     # in Pi0
    # (a) force on charge: potential gamma c^2 m dm  per mass; integrated pressure bound on the wall via charge balance:
    P_a = g * rhoc2 * abs(mu_nr) * (dQ_tilt + m_cross)        # Pi0
    # (b) feedback on the clock: relative change of K_bar  ~ gamma rho c^2 |m| (|n| + v_c/c) * L K0 / Pi0 ... (see header)
    LK0 = 3 * H0 * w * kpc / c
    dK_rel = g * rhoc2 * abs(mu_nr) * (vc / c) * LK0
    print(f"   wall (r0={r0},w={w}): DeltaPhi/c^2 = {dPhi:.2e} (lapse; cancels in the mismatch);  n^2/2 = {dQ_tilt:.1e};"
          f"  n v_c/c = {m_cross:.1e}")
    print(f"        (a) pressure via charge <= {P_a:.1e} Pi0 ;  (b) clock feedback dK/K ~ {dK_rel:.1e} -> {0.5*2*dK_rel:.1e} Pi0")

print("\n(iii) hypothetical lapse relaxation (K -> K0/2 by Q_T -> 1/2 inside instead of by tilt):")
for w in [25, 100, 600]:
    cost = (0.5 * c / (3 * H0 * w * kpc))**2         # (P/2) alpha |a|^2 / Pi0, |a| = c^2 dQ / w
    rhoc2 = 20.7 * (c / SIGS)**2
    lock = 0.5 * g * rhoc2 * 0.25
    print(f"   w = {w:4d} kpc:  a.C.a cost ~ {cost:.1e} Pi0  (vs gain 0.5 Pi0)  -> excluded; L_TPsi would be ~{lock:.2f} Pi0 (only in this excluded case)")
