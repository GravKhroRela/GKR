"""1232 Q3/Q5 - pressure budget suggested by the trapped Fermi gas: what pressure could the charge carry at the wall,
and what is the bound on a zero-field 'condensation energy' -eps_c lam (uniform gain of activity)?
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1232/V')
import numpy as np
from lib1232 import G, FOURPIG, A0, SIGS, PI0, MW, N_MW, q_law, REX

print("=== A. law charge at radius r (MW): latent heat sig*^2 rho, cold-charge pressure ceiling tau rho V^2/2 (tau < 0.03) ===")
for r in [100.0, 150.0, 180.0]:
    gb = MW.gb(r)
    q = q_law(gb)
    g = gb + q
    Vc2 = g * r
    # law charge density: rho = (1/4piG r^2) d(r^2 q)/dr, numerically
    h = 1e-3 * r
    qp, qm = q_law(MW.gb(r + h)), q_law(MW.gb(r - h))
    rho = ((r + h)**2 * qp - (r - h)**2 * qm) / (2 * h) / (FOURPIG * r**2)
    S = SIGS**2 * rho
    Pmax = 0.03 * rho * Vc2 / 2
    print(f"   r = {r:5.0f} kpc: V_c = {np.sqrt(Vc2):5.1f} km/s, rho = {rho:.3e} Msun/kpc^3, sig*^2 rho = {S/PI0:6.2f} PI0,"
          f" max cold pressure (tau=0.03) = {Pmax/PI0:.3f} PI0")
    for need in [1.6, 15.0]:
        sp = np.sqrt(need * PI0 / rho)
        print(f"        pressure {need:5.1f} PI0 needs sigma_p = {sp:6.1f} km/s = {sp/np.sqrt(Vc2):.2f} V_c  (allowed: < 0.12 V_c)")

print("\n=== B. uniform zero-field gain -eps_c lam (a 'condensation energy' of the rotors themselves) ===")
# background (q = 0): coexistence needs E(1) - E(0) = PI0/2 - sig*^2 rho_bar - eps_c > 0 at all z (relaxed clock),
# sig*^2 rho_bar = PI0/25.1 today; PI0 grows as H^2 while eps_c is constant -> binding constraint today.
rb = 1 / 25.1
print(f"   background stability (coexistence, relaxed clock): eps_c < (1/2 - 1/25.1) PI0 = {0.5-rb:.3f} PI0 ;"
      f" no spontaneous birth: eps_c < (1 - 1/25.1) PI0 = {1-rb:.3f} PI0")
print("   push on the wall from a uniform gain = int eps_c |lam'| dr = eps_c  -> at most 0.46 PI0, vs >= 1.6 PI0 needed (wide wall)")
print("   (same bound as dossier 1227 for the imposed Berry rotation, 0.46 PI0)")
