"""V3c: 1216 identity on the relaxed (anchored) profiles of v3: F_total = Pi(1) + B + C - J_c + dF_h.
J_c = 0 (charge entirely in lam = 1 region). F_total > 0 means the anchor at r_ex pulls the wall
outward, i.e. without the anchor the wall retreats into the charge (1215/1216)."""
import numpy as np
import v3_ring_relax as V3
from lib1224 import *
r, q = V3.r, V3.q
def balance(u, h):
    up = np.gradient(u, r); l = lam_of(u); absA = np.abs(A_of(u))
    B = 2 * KU * np.trapezoid(up**2 / r, r)
    C = np.trapezoid((2 * q / r) * ((1 - l) * dV(q) + (1 - l)**2 * q) / FOURPIG, r)
    dFh = -np.trapezoid(np.gradient(h, r) * absA, r)
    return Pi(1.0), B, C, dFh
print("case                 Pi(1)     B       C      dF_h    F_total  (Pi0)")
for h0, r1, r2 in [(0, 0, 0), (4, 400, 700), (16, 400, 700), (40, 300, 450), (8, 180, 400), (30, 180, 400), (100, 200, 330)]:
    h = V3.ring(h0, r1, r2) if h0 else np.zeros_like(r)
    u = V3.relax(h, V3.u0)
    P, B, C, d = balance(u, h)
    lam = lam_of(u)
    print("h0=%3d ring[%3d,%3d]  %.2f  %6.2f  %6.2f  %+7.2f  %+7.2f   lam(200,300,400)=%.2f,%.2f,%.2f"
          % (h0, r1, r2, P / PI0, B / PI0, C / PI0, d / PI0, (P + B + C + d) / PI0,
             *np.interp([200, 300, 400], r, lam)))
