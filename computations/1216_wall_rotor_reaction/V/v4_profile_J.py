"""1216 / V - Q3: required rotor gain J(r) = -P(r) along two law-preserving walls (lam = 1 up to r_ex = 180 kpc),
compared with the largest field-dependent rotor energy available locally, the co-energy U1*(g)/4piG."""
import numpy as np
from lib1216 import *
from v2_mw_required_P import bar, N, REX
from v3_flat_core import step_fields

for r0, w in [(180.0, 600.0), (180.0, 100.0)]:
    print(f"wall: lam = 1 for r < {r0:.0f}, C^2 step to 0 over w = {w:.0f} kpc (R_h = {r0 + w/2:.0f}); charge = law up to r_ex, empty beyond")
    print("      r     lam      q/a0     P_q(v26)     J_required   U1*(g)/4piG   J/U*    J/D")
    for f in [0.05, 0.15, 0.3, 0.5, 0.7, 0.85, 0.95]:
        r = np.array([r0 + f * w])
        lam, u, up, upp = step_fields(r, r0, w)
        lamu = (np.pi / 2) * np.sin(np.pi * u)
        q = G * N / r**2
        J = dPi(lam) + Pq(lam, q) - KU * (upp + 2 * up / r) / lamu
        Us = U1_star(bar.gb(r[0]) + q[0]) / FOURPIG
        print(f"   {r[0]:6.0f}  {lam[0]:.4f}  {q[0]/A0:.5f}   {Pq(lam, q)[0]/D:7.3f} D   {J[0]/D:8.3f} D   {Us/D:8.4f} D   {J[0]/Us:6.1f}  {J[0]/D:6.2f}")
