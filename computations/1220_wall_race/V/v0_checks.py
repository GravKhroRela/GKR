"""1220 / V - v0: constants and wall pressure cross-checked against 1216 (v3_flat_core_out.txt) and 1215."""
import sys
from lib1220 import *

g = SAMPLE[2]
print(f"PI0 = {PI0:.4e} Msun(km/s)^2/kpc^3, KU = {KU:.4e}, A0 = {A0:.1f}, rhobar_c = {RHOBAR_C:.2f} Msun/kpc^3 = {RHOBAR_C/RHOCRIT0:.3f} rho_crit")
print(f"MW: Vf = {g.Vf:.1f} km/s, Mc = M_law(180) = {g.Mc:.4e} (1216: 1.214e12)")
ref = {(180, 25): (76.37, 72.298, 3.575), (180, 100): (17.31, 15.188, 1.627), (180, 300): (4.44, 3.583, 0.356), (180, 600): (1.83, 1.255, 0.078)}
for (r0, w), (Fr, Br, Cr) in ref.items():
    F, B, C, Jc = F_wall(g, r0, g.Mc, w)
    print(f" wall at r_ex, w={w:4.0f}: F={F/PI0:7.3f} (1216 {Fr}), B={B/PI0:7.3f} ({Br}), C={C/PI0:6.3f} ({Cr}), Jc={Jc/PI0:.3f}")
F0, _, C0, _ = F_wall(g, 180.0, g.Mc, 0)
print(f" thin wall at r_ex, no tension: F = {F0/PI0:.3f} PI0 = U1(q_b)/4piG + Pi(1) ; q_b^2/8piG = {(G*g.Mc/180**2)**2/(2*FOURPIG)/PI0:.3f}")
